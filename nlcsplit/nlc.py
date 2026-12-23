"""VV10 / rVV10 非局域关联能的显式双重积分与片断-成对分解。

核定义（参照 = PySCF 原生 C 核 `libdft.VXC_vv10nlc`，不是 libxc；见下方"裁判是谁"）：
    w0(r)  = sqrt( C |grad rho|^4 / rho^4 + (4 pi / 3) rho )
    kappa(r) = b (3 pi / 2) (rho / 9 pi)^(1/6)
    g  = w0(r) R^2 + kappa(r),  g' = w0(r') R^2 + kappa(r')   # 同中心配对
    Phi = -3 / (2 g g' (g + g'))
    E_NL  = 1/2 sum_i sum_j w_i rho_i w_j rho_j Phi_ij
    E_loc = beta int rho dr,   beta = (1/32)(3/b^2)^(3/4)
    E_NLC = E_loc + E_NL

这里是 O(N^2) 的显式实现：价值不在"真值"，在于把核折叠成点值后再摊回 (i,j) 对，
从而可按片段归属；对表用两个独立程序（见 step_e_kernel.py）。

**裁判是谁**（2026-09-29 读源码纠正，此前一律误标为 "libxc"）：
`pyscf.dft.numint.nr_nlc_vxc` 内部调的是 PySCF 自己的 `_vv10nlc`，**不经过 libxc**
（libxc 只负责半局域那部分）。所以本项目实际的对照是
  (1) PySCF 原生 VV10 核（同一程序库的另一套实现，逐点差 ≤3e-5 kcal/mol）
  (2) ORCA 6.0.1（`ref/h2o_wb97xv.out`，真正独立程序，差 6e-4 kcal/mol）
论文与日志里凡"与 libxc 一致"的说法都要按此改写；若要引入 libxc 本尊的 VV10
作第三方裁判，得直接调 libxc 的 `xc_nlc_vxc`，PySCF 这条路径给不了。
"""
import numpy as np

PI = np.pi
BETA_EXP = 0.75
RHO_FLOOR = 1.0e-12   # 远区 rho->0 时 |grad rho|^4/rho^4 会 0/0 或下溢（实测 sto-3g level2 出 NaN）
BOHR_TO_ANG = 1.0 / 1.8897261254  # 与 geomlib / step_h_s22 / step_f_dispersion 统一换算常量


def vv10_fields(rho, sigma, b, C, rho_floor=RHO_FLOOR):
    """由密度与其梯度模方给出 w0、kappa。

    返回 (w0, kappa, keep)，keep 是布尔掩码：密度低于 rho_floor 的点不参与双重积分。
    """
    rho = np.asarray(rho)
    sigma = np.asarray(sigma)
    keep = rho > rho_floor
    rho_safe = np.where(keep, rho, rho_floor)
    w0 = np.sqrt(C * sigma ** 2 / rho_safe ** 4 + (4.0 / 3.0) * PI * rho_safe)
    kap = b * (1.5 * PI) * (rho_safe / (9.0 * PI)) ** (1.0 / 6.0)
    return w0, kap, keep


def local_term(beta, wr):
    """E_loc = beta * integral(rho dr)，wr 为 weight*rho。"""
    return beta * wr.sum()


def pair_energy(coords, wr, w0, kap, iA, iB, block=256, wB=None, pairing="same-centre"):
    """0.5 * sum_{i in A} sum_{j in B} wr_i wr_j Phi_ij

    传同一个索引集合即得该子块的自身项；A != B 时给的是"半份"成对项，
    因此总和有 E = sum_A E_AA + 2 sum_{A<B} E_AB 的关系（可加性可校验）。
    wB 给定时，B 侧用 wB 而 A 侧用 wr —— 软分区要靠它传两套归属权重。

    pairing 决定 g/g' 怎么配对（`step_e_kernel.py` 用 PySCF 原生核判别，kcal/mol 偏差）：
      "same-centre"  g = w0_i R² + κ_i , g' = w0_j R² + κ_j   → 与 PySCF 原生核、ORCA 6.0.1 一致（0.0000）
      "cross"        g = w0_j R² + κ_i , g' = w0_i R² + κ_j   → 高 +0.13(水)/+0.42(Ar)，是错的
    默认取 same-centre；cross 留着做"定义敏感性"的可审计对照。

    R² 用极化恒等式 |a-b|² = |a|²+|b|²-2a·b 走一次 gemm，而不是先做
    (block,n,3) 的位移张量：后者在水苯二聚体尺度上要多占 5 倍内存。
    """
    if pairing not in ("same-centre", "cross"):
        raise ValueError(f"未知 pairing {pairing!r}，可选 'same-centre' / 'cross'")
    iA = np.asarray(iA)
    iB = np.asarray(iB)
    cA = coords[iA]
    cB = coords[iB]
    if len(iA) == 0 or len(iB) == 0:
        return 0.0
    wb = wr if wB is None else wB
    r2B = np.einsum("ij,ij->i", cB, cB)
    w0B, kapB, wrB = w0[iB], kap[iB], wb[iB]
    w0A, kA, wrA = w0[iA], kap[iA], wr[iA]
    s = 0.0
    for p0 in range(0, len(iA), block):
        sl = slice(p0, min(p0 + block, len(iA)))
        A = cA[sl]
        R2 = np.einsum("ij,ij->i", A, A)[:, None] + r2B[None, :] - 2.0 * (A @ cB.T)
        np.maximum(R2, 0.0, out=R2)
        if pairing == "same-centre":
            g = R2 * w0A[sl][:, None] + kA[sl][:, None]
            gp = R2 * w0B[None, :] + kapB[None, :]
        else:
            g = R2 * w0B[None, :] + kA[sl][:, None]
            gp = R2 * w0A[sl][:, None] + kapB[None, :]
        phi = -1.5 / (g * gp * (g + gp))
        phi *= wrB[None, :]
        s += float(np.dot(phi.sum(axis=1), wrA[sl]))
    return 0.5 * s


def fragment_decomposition(coords, weights, rho, sigma, fragments,
                           b=6.0, C=0.01, owner=None, soft=None, rho_floor=RHO_FLOOR,
                           closure_check=False, closure_rtol=1e-9):
    """按片段归属给出 E_NLC 的分块分解。

    参数
      fragments : list[list[int]]  原子序号分组（片段定义）
      owner     : (N,) int         每个网格点归属的原子序号；None 时按最近原子硬指派
      soft      : (natm, N) 或 None  逐点归属权重（例如 Becke 分区因子）；
                                   给了它就做软分区，此时要求 sum_a soft[a] == 1
      rho_floor : 密度下限，低于它的网格点不参与双重积分（远区 0/0 与下溢）

    返回 dict：{'E_loc', 'E_nl', 'E_total', 'intra': {k:..}, 'inter': {(k,l):..}}
    inter[(A,B)] 是**整份**交叉贡献（不是半份），故 E_nl = Σ intra + Σ inter。
    """
    coords = np.asarray(coords)
    weights = np.asarray(weights)
    w0, kap, keep = vv10_fields(rho, sigma, b, C, rho_floor)
    wr = weights * rho
    beta = (1.0 / 32.0) * (3.0 / (b * b)) ** BETA_EXP
    npts = len(coords)
    nf = len(fragments)

    if soft is not None:
        soft = np.asarray(soft)
        dev = np.abs(soft.sum(axis=0) - 1.0).max()
        if dev > 1e-8:
            raise ValueError(f"软分区权重每点之和偏离 1 达 {dev:.3e}，不可用")
        keepf = keep.astype(float)
        fw = [sum(soft[a] for a in fragments[k]) * keepf for k in range(nf)]
        def blk(A, B):
            return _soft_pair(coords, wr, w0, kap, fw[A], fw[B])
    else:
        if owner is None:
            raise ValueError("需要 owner（硬分区）或 soft（软分区权重）之一")
        idx_of = {k: np.where(np.isin(owner, fragments[k]) & keep)[0] for k in range(nf)}
        def blk(A, B):
            return pair_energy(coords, wr, w0, kap, idx_of[A], idx_of[B])

    out = {"E_loc": local_term(beta, wr), "n_dropped": int((~keep).sum()),
           "intra": {}, "inter": {}}
    for A in range(nf):
        out["intra"][A] = blk(A, A)
        for B in range(A + 1, nf):
            out["inter"][(A, B)] = 2.0 * blk(A, B)
    out["E_nl"] = sum(out["intra"].values()) + sum(out["inter"].values())
    out["E_total"] = out["E_loc"] + out["E_nl"]
    if closure_check:
        # E_nl 按定义就是那些块的和，所以"块和 == E_nl"这种断言恒真、永不触发。
        # 这里另走一条不切片段的路径：同一批保留点上一次算完，拿它当独立参照。
        allkept = np.where(keep)[0]
        e_ref = float(pair_energy(coords, wr, w0, kap, allkept, allkept))
        out["E_nl_ref"] = e_ref
        dev = abs(out["E_nl"] - e_ref)
        if dev > closure_rtol * max(abs(e_ref), 1e-300):
            raise AssertionError(
                f"分块和 {out['E_nl']!r} 与一次算完 {e_ref!r} 差 {dev:.3e} Ha，"
                f"超过容差 {closure_rtol:g}——片段索引或因子 2 的记账有问题")
    return out


def _soft_pair(coords, wr, w0, kap, fA, fB):
    """软分区块：0.5·ΣΣ (wρf^A)_i (wρf^B)_j Φ_ij。

    直接复用 pair_energy 的 gemm 路径：把逐点归属权重折进 wr，全点求和。
    f 里已乘过 keep，被丢掉的点权重为 0，不必再传索引。
    """
    n = len(coords)
    allr = np.arange(n)
    return pair_energy(coords, wr * fA, w0, kap, allr, allr, wB=wr * fB)


def _atom_weights_on_kept(natm, keep, owner=None, soft=None):
    """返回保留网格点上的每原子归属权重矩阵 (natm, n_kept)，并检查输入合法性。"""
    idx_kept = np.where(keep)[0]
    if soft is not None:
        soft = np.asarray(soft, dtype=float)
        if soft.shape != (natm, len(keep)):
            raise ValueError(f"soft 形状 {soft.shape} 与 (natm={natm}, npts={len(keep)}) 不符")
        dev = float(np.abs(soft.sum(axis=0) - 1.0).max())
        if dev > 1e-8:
            raise ValueError(f"软分区权重每点之和偏离 1 达 {dev:.3e}，不可用")
        return idx_kept, soft[:, idx_kept]
    if owner is None:
        raise ValueError("需要 owner（硬分区）或 soft（软分区权重）之一")
    owner = np.asarray(owner, dtype=int)
    if len(owner) != len(keep):
        raise ValueError(f"owner 长度 {len(owner)} 与网格点数 {len(keep)} 不符")
    w = np.zeros((natm, len(idx_kept)), dtype=float)
    own_k = owner[idx_kept]
    valid = (own_k >= 0) & (own_k < natm)
    w[own_k[valid], np.where(valid)[0]] = 1.0
    return idx_kept, w


def atom_pair_decomposition(coords, weights, rho, sigma, natm, fragments,
                            b=6.0, C=0.01, owner=None, soft=None, rho_floor=RHO_FLOOR,
                            closure_check=True, closure_rtol=1e-9, block=512):
    """按原子对记账的 E_NLC 分解，单位 Hartree (Ha)。

    原子对矩阵 `E_atom` 形状为 `(natm, natm)`，按严格半块记账定义：
      - `E_atom[a, a] = 0.5 * sum_{i,j} (wρ s_a)_i (wρ s_a)_j Φ_ij`（原子自块）；
      - `E_atom[a, b] = E_atom[b, a] = 0.5 * sum_{i,j} (wρ s_a)_i (wρ s_b)_j Φ_ij`（`a != b` 半块）。
    在该定义下：
      - 全体求和恒等于总非局域能：`E_atom.sum() == E_nl`；
      - 任意跨片段原子对 `(a in A, b in B)` (`A != B`) 的完整片间贡献为 `2.0 * E_atom[a, b]`
        （同时也在返回字典的 `E_atom_full` 中给出便于直接读取），且
        `sum_{a in A, b in B} 2.0 * E_atom[a, b] == inter[(A, B)]`。
    """
    coords = np.asarray(coords, dtype=float)
    weights = np.asarray(weights, dtype=float)
    rho = np.asarray(rho, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    w0, kap, keep = vv10_fields(rho, sigma, b, C, rho_floor)
    wr = weights * rho
    beta = (1.0 / 32.0) * (3.0 / (b * b)) ** BETA_EXP
    idx_kept, W_atom = _atom_weights_on_kept(natm, keep, owner=owner, soft=soft)

    cK = coords[idx_kept]
    r2K = np.einsum("ij,ij->i", cK, cK)
    w0K, kK, wrK = w0[idx_kept], kap[idx_kept], wr[idx_kept]
    FW = W_atom * wrK[None, :]

    E_mat = np.zeros((natm, natm), dtype=float)
    for p0 in range(0, len(idx_kept), block):
        sl = slice(p0, min(p0 + block, len(idx_kept)))
        A = cK[sl]
        R2 = r2K[sl][:, None] + r2K[None, :] - 2.0 * (A @ cK.T)
        np.maximum(R2, 0.0, out=R2)
        g = R2 * w0K[sl][:, None] + kK[sl][:, None]
        gp = R2 * w0K[None, :] + kK[None, :]
        phi = -1.5 / (g * gp * (g + gp))
        T = phi @ FW.T
        E_mat += 0.5 * (FW[:, sl] @ T)
    E_atom = 0.5 * (E_mat + E_mat.T)

    nf = len(fragments)
    intra = {}
    inter = {}
    for A_idx in range(nf):
        fA = fragments[A_idx]
        intra[A_idx] = float(E_atom[np.ix_(fA, fA)].sum())
        for B_idx in range(A_idx + 1, nf):
            fB = fragments[B_idx]
            inter[(A_idx, B_idx)] = float(2.0 * E_atom[np.ix_(fA, fB)].sum())

    E_nl = float(E_atom.sum())
    E_loc = float(local_term(beta, wr))
    E_atom_full = 2.0 * E_atom
    np.fill_diagonal(E_atom_full, np.diag(E_atom))

    out = {
        "unit": "Ha",
        "definition": "symmetric half-block E_atom[a,b] so E_atom.sum()==E_nl; inter_ab = 2*E_atom[a,b]",
        "E_loc": E_loc,
        "E_nl": E_nl,
        "E_total": E_loc + E_nl,
        "E_atom": E_atom,
        "E_atom_full": E_atom_full,
        "intra": intra,
        "inter": inter,
        "fragments": [list(f) for f in fragments],
        "n_dropped": int((~keep).sum()),
    }

    if closure_check:
        e_ref = float(pair_energy(coords, wr, w0, kap, idx_kept, idx_kept, block=block))
        out["E_nl_ref"] = e_ref
        dev_total = abs(E_nl - e_ref)
        if dev_total > closure_rtol * max(abs(e_ref), 1e-300):
            raise AssertionError(
                f"原子对矩阵总和 {E_nl!r} 与全网格参照 {e_ref!r} 差 {dev_total:.3e} Ha，"
                f"超过容差 {closure_rtol:g}")
        agg_sum = sum(intra.values()) + sum(inter.values())
        dev_agg = abs(agg_sum - e_ref)
        if dev_agg > 1e-10 * max(1.0, abs(e_ref)) or dev_agg > closure_rtol * max(abs(e_ref), 1e-300):
            raise AssertionError(
                f"原子对聚合之和 {agg_sum!r} 与全网格参照 {e_ref!r} 差 {dev_agg:.3e} Ha")
    return out


def distance_binned_inter_energy(coords, weights, rho, sigma, fragments, bin_edges,
                                 b=6.0, C=0.01, owner=None, soft=None, rho_floor=RHO_FLOOR,
                                 unit="Angstrom", block=512, ref_inter=None):
    """按格点对距离 R = |r_i - r_j| 对每个跨片段对 (A < B) 分箱统计整份片间贡献 E_AB(R)。

    默认 `unit='Angstrom'`（使用与 geomlib/step_h_s22 一致的 `BOHR_TO_ANG = 1 / 1.8897261254`）；
    若传 `bin_edges[-1] = np.inf` 可覆盖全体长程点对。
    末尾硬断言各分箱之和与 `fragment_decomposition(... )["inter"][(A, B)]` 一致到 `< 1e-11 * max(1, |total|)`。
    """
    if unit == "Angstrom":
        scale = BOHR_TO_ANG
    elif unit == "Bohr":
        scale = 1.0
    else:
        raise ValueError(f"未知 unit {unit!r}，仅支持 'Angstrom' 或 'Bohr'")

    edges = np.asarray(bin_edges, dtype=float)
    if edges.ndim != 1 or len(edges) < 2 or not np.all(np.diff(edges) > 0):
        raise ValueError("bin_edges 必须是严格单调递增的一维数组（长度 >= 2）")
    if edges[0] < 0.0:
        raise ValueError("bin_edges 下界必须 >= 0")
    edges_bohr2 = np.where(np.isfinite(edges), (edges / scale) ** 2, np.inf)

    coords = np.asarray(coords, dtype=float)
    weights = np.asarray(weights, dtype=float)
    rho = np.asarray(rho, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    w0, kap, keep = vv10_fields(rho, sigma, b, C, rho_floor)
    wr = weights * rho
    nbins = len(edges) - 1
    nf = len(fragments)

    if soft is not None:
        soft = np.asarray(soft, dtype=float)
        dev = float(np.abs(soft.sum(axis=0) - 1.0).max())
        if dev > 1e-8:
            raise ValueError(f"软分区权重每点之和偏离 1 达 {dev:.3e}，不可用")
        keepf = keep.astype(float)
        frag_masks_w = [(sum(soft[a] for a in fragments[k]) * keepf) for k in range(nf)]
    else:
        if owner is None:
            raise ValueError("需要 owner（硬分区）或 soft（软分区权重）之一")
        owner_arr = np.asarray(owner, dtype=int)
        frag_masks_w = [
            (np.isin(owner_arr, fragments[k]) & keep).astype(float) for k in range(nf)
        ]

    pairs = {}
    for A_idx in range(nf):
        idxA = np.where(frag_masks_w[A_idx] > 0.0)[0]
        if len(idxA) == 0:
            cA = np.empty((0, 3))
            r2A = w0A = kA = wa = np.empty(0)
        else:
            cA = coords[idxA]
            r2A = np.einsum("ij,ij->i", cA, cA)
            w0A, kA = w0[idxA], kap[idxA]
            wa = wr[idxA] * frag_masks_w[A_idx][idxA]
        for B_idx in range(A_idx + 1, nf):
            idxB = np.where(frag_masks_w[B_idx] > 0.0)[0]
            bin_e = np.zeros(nbins, dtype=float)
            if len(idxA) > 0 and len(idxB) > 0:
                cB = coords[idxB]
                r2B = np.einsum("ij,ij->i", cB, cB)
                w0B, kB = w0[idxB], kap[idxB]
                wb = wr[idxB] * frag_masks_w[B_idx][idxB]
                for p0 in range(0, len(idxA), block):
                    sl = slice(p0, min(p0 + block, len(idxA)))
                    A_pts = cA[sl]
                    R2 = r2A[sl][:, None] + r2B[None, :] - 2.0 * (A_pts @ cB.T)
                    np.maximum(R2, 0.0, out=R2)
                    g = R2 * w0A[sl][:, None] + kA[sl][:, None]
                    gp = R2 * w0B[None, :] + kB[None, :]
                    phi = -1.5 / (g * gp * (g + gp))
                    contrib = (wa[sl][:, None] * phi) * wb[None, :]
                    bidx = np.searchsorted(edges_bohr2, R2.ravel(), side="right") - 1
                    valid = (bidx >= 0) & (bidx < nbins)
                    if np.any(valid):
                        bin_e += np.bincount(
                            bidx[valid], weights=contrib.ravel()[valid], minlength=nbins
                        )
            total = float(bin_e.sum())
            if ref_inter is not None and (A_idx, B_idx) in ref_inter:
                expected = float(ref_inter[(A_idx, B_idx)])
            else:
                expected = float(
                    2.0 * pair_energy(
                        coords, wr * frag_masks_w[A_idx], w0, kap, idxA, idxB,
                        block=block, wB=wr * frag_masks_w[B_idx],
                    )
                )
            if abs(total - expected) >= 1e-11 * max(1.0, abs(total)):
                raise AssertionError(
                    f"距离分箱总和 {total:.12g} 与 inter[{(A_idx, B_idx)}] "
                    f"= {expected:.12g} 不符（残差 {abs(total - expected):.3e}），请检查 bin_edges 是否覆盖全距离")
            pairs[(A_idx, B_idx)] = {
                "bin_energies": bin_e,
                "cum_energies": np.cumsum(bin_e),
                "total_inter": total,
            }

    if nf == 2:
        p01 = pairs[(0, 1)]
        return {
            "unit": unit,
            "bin_edges": edges,
            "bin_energies": p01["bin_energies"],
            "cum_energies": p01["cum_energies"],
            "total_inter": p01["total_inter"],
            "pairs": pairs,
        }
    tot_bins = sum((v["bin_energies"] for v in pairs.values()), np.zeros(nbins, dtype=float))
    return {
        "unit": unit,
        "bin_edges": edges,
        "bin_energies": tot_bins,
        "cum_energies": np.cumsum(tot_bins),
        "total_inter": float(tot_bins.sum()),
        "pairs": pairs,
    }


def two_zone_attribution(
    bin_edges,
    scheme_bins,
    r_cut=4.5,
    ref_totals=None,
    rtol=1e-9,
):
    """Two-zone real-space attribution protocol: E_AB = E_interface(R < r_cut) + E_asymp(R >= r_cut).

    Separates the partition-sensitive short-range contact interface (R < r_cut) from the
    partition-invariant asymptotic dispersion tail (R >= r_cut) across a set of real-space
    partition schemes, without modifying total energies or introducing empirical damping.

    Parameters
    ----------
    bin_edges : array-like of shape (nbins + 1,)
        Monotonically increasing distance bin edges (typically in Angstrom, ending with np.inf).
        r_cut must coincide with an interior bin edge so no interpolation error is introduced.
    scheme_bins : dict[str, array-like]
        Mapping scheme_name -> 1D array of length nbins (per-bin inter-fragment energies).
    r_cut : float
        Zone boundary separating contact interface (R < r_cut) and asymptotic tail (R >= r_cut).
    ref_totals : dict[str, float] | None
        Optional independent reference totals E_AB per scheme; if supplied, exact additivity
        E_interface + E_asymp == ref_totals[s] is enforced within rtol.
    """
    edges = np.asarray(bin_edges, dtype=float)
    if edges.ndim != 1 or len(edges) < 3 or not np.all(np.diff(edges) > 0):
        raise ValueError("bin_edges must be strictly increasing with at least 2 bins")
    if not scheme_bins:
        raise ValueError("scheme_bins must be a non-empty dict")

    nbins = len(edges) - 1
    finite_edges = edges[:-1]
    matches = np.where(np.isclose(finite_edges, float(r_cut), rtol=0.0, atol=1e-9))[0]
    if len(matches) != 1 or matches[0] == 0:
        raise ValueError(
            f"r_cut={r_cut} must coincide with an interior bin edge in bin_edges; "
            f"available interior edges: {finite_edges[1:].tolist()[:10]}..."
        )
    cut_idx = int(matches[0])

    schemes = list(scheme_bins.keys())
    mat = np.vstack([np.asarray(scheme_bins[s], dtype=float) for s in schemes])
    if mat.shape != (len(schemes), nbins):
        raise ValueError(f"Expected bin arrays of length {nbins}, got shape {mat.shape}")

    e_interface = {}
    e_asymp = {}
    e_total = {}
    for idx, s in enumerate(schemes):
        ei = float(mat[idx, :cut_idx].sum())
        ea = float(mat[idx, cut_idx:].sum())
        et = ei + ea
        if ref_totals is not None and s in ref_totals:
            ref_v = float(ref_totals[s])
            if abs(et - ref_v) > rtol * max(1.0, abs(ref_v)):
                raise AssertionError(
                    f"Two-zone additivity closure failed for {s}: "
                    f"E_interface + E_asymp = {et:.12g} != ref {ref_v:.12g} "
                    f"(diff {abs(et - ref_v):.3e})"
                )
        e_interface[s] = ei
        e_asymp[s] = ea
        e_total[s] = et

    if_vals = np.array([e_interface[s] for s in schemes], dtype=float)
    as_vals = np.array([e_asymp[s] for s in schemes], dtype=float)
    tot_vals = np.array([e_total[s] for s in schemes], dtype=float)

    bin_spans = mat.max(axis=0) - mat.min(axis=0)
    l1_total = float(bin_spans.sum())
    l1_interface = float(bin_spans[:cut_idx].sum())
    l1_asymp = float(bin_spans[cut_idx:].sum())
    l1_if_frac = float(l1_interface / l1_total) if l1_total > 0.0 else 1.0

    asymp_mean = float(as_vals.mean())
    tot_mean = float(tot_vals.mean())
    asymp_frac_mean = float(asymp_mean / tot_mean) if abs(tot_mean) > 1e-15 else 0.0

    return {
        "r_cut": float(r_cut),
        "cut_index": cut_idx,
        "schemes": schemes,
        "E_interface": e_interface,
        "E_asymp": e_asymp,
        "E_total": e_total,
        "interface_span": float(if_vals.max() - if_vals.min()),
        "asymp_span": float(as_vals.max() - as_vals.min()),
        "total_span": float(tot_vals.max() - tot_vals.min()),
        "asymp_mean": asymp_mean,
        "asymp_fraction": asymp_frac_mean,
        "l1_total": l1_total,
        "l1_interface": l1_interface,
        "l1_asymp": l1_asymp,
        "l1_interface_fraction": l1_if_frac,
    }
