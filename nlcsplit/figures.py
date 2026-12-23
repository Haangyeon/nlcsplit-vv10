"""出图：读 step_*.py 的 JSON 侧车，不解析日志文本。

图 1  吸引/排斥分开：每体系 ΔE_NLC 与 ΔE_xc(其余) 两根柱（色散体系里后者是正的）
图 2  归属方案不确定度：跨度占 |P_frz| 的百分比，按体系类型排
图 3  P2 的主图：可证屏蔽的代价。数据源走 load_cited()，即**论文点名的那两个
      evidence/scaling 工件**，并且两个时间窗一起画 —— 少画一窗等于替正文少报一个
      对本方不利的数。只有单窗可用时退回单窗并打印警告，不静默。
"""
import json
import math
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from nlcsplit import geomlib
from nlcsplit import figstyle as st

EN = lambda r: geomlib.S22_EN.get(r["name"], r["name"])

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)   # 仓库根：被论文引用的工件都以它为起点
OUT = os.path.join(HERE, "..", "figs")
os.makedirs(OUT, exist_ok=True)


def load(name):
    """读侧车。只读**被 git 跟踪、被论文引用**的那一份。

    09-30 之前 fig3 走的是 `logs/step_j.json`——那是同一天晚些时候的一次运行，
    5 行，而且 logs/ 下的 step_j 没有被跟踪；论文和 §6 表引的却是
    `evidence/scaling/step_j.json`（6 行，09-29）。图和数据源就此分叉：
    读者对着正文核图，会看到图上少一档体系。所以现在按仓库根相对路径取被引工件。
    """
    p = os.path.join(HERE, "logs", name)
    if not os.path.exists(p):
        return None
    return json.load(open(p, encoding="utf-8"))


def load_cited(rel):
    p = os.path.join(ROOT, rel.replace("/", os.sep))
    if not os.path.exists(p):
        print(f"警告：被引工件不存在，跳过 {rel}")
        return None
    return json.load(open(p, encoding="utf-8"))


def fig1(rows):
    st.rc()
    labels = [EN(r) for r in rows]
    nlc = [r["dnlc"] for r in rows]
    rest = [r["dxc"] - r["dnlc"] for r in rows]
    x = range(len(rows))
    fig, ax = plt.subplots(figsize=(6.3, 3.1))
    w = 0.34
    ax.bar([i - w / 2 for i in x], nlc, w, label=r"$\Delta E_{\rm NLC}$ (VV10 term)",
           color=st.BLUE, edgecolor="none", zorder=2)
    ax.bar([i + w / 2 for i in x], rest, w,
           label=r"$\Delta E_{\rm xc}$ rest (semilocal + exact exch.)", color=st.ORANGE,
           edgecolor="none", zorder=2)
    ax.axhline(0, color=st.INK, lw=0.7, zorder=3)
    # 零线贴着上边缘时读者会把它当成上边框。上方留出可见空隙，它才是一条参照线。
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.12 * (hi - lo))
    ax.set_xticks(list(x))
    # 作者："横轴标签非要搞那么长么，建议缩写，在图题下面解释。"
    # A/B = 两个苯二聚体几何；Bz = benzene；其余即相应二聚体的化学式。解释写进图注。
    SHORT = {"benzene dimer A": "A", "benzene dimer B": "B",
             "benzene···H2O": "Bz·H2O", "benzene···NH3": "Bz·NH3",
             "benzene···CH4": "Bz·CH4"}
    SCRIPT = {"(H2O)2": "(H$_2$O)$_2$", "(NH3)2": "(NH$_3$)$_2$",
              "(CH4)2": "(CH$_4$)$_2$"}
    ax.set_xticklabels([SHORT.get(l, SCRIPT.get(l, l)) for l in labels], rotation=0)
    ax.set_ylabel("kcal/mol")
    ax.set_title("Attraction vs repulsion inside $E_{\\rm xc}$ (superposition, no BSSE)",
                 loc="left", fontsize=8.8)
    st.tidy(ax)
    st.legend(ax, loc="lower right", ncol=1)
    fig.tight_layout()
    f = os.path.join(OUT, "fig1_xc_split.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.03)
    return f


def fig2(rows):
    st.rc()
    rows = [r for r in rows if r["pint"].get("becke")]
    SHORT = {"benzene dimer A": "Bz dimer A", "benzene dimer B": "Bz dimer B",
             "benzene···CH4": "Bz···CH4", "benzene···NH3": "Bz···NH3",
             "benzene···H2O": "Bz···H2O",
             "(H2O)2": "(H$_2$O)$_2$", "(NH3)2": "(NH$_3$)$_2$", "(CH4)2": "(CH$_4$)$_2$"}
    order = sorted(((SHORT.get(EN(r), EN(r)), r["span"] / abs(r["pint"]["becke"]) * 100, r["span"])
                    for r in rows), key=lambda t: -t[1])
    fig, ax = plt.subplots(figsize=(6.2, 3.7))
    ax.barh([o[0] for o in order], [o[1] for o in order], color=st.SLATE,
            height=0.56, edgecolor="none", zorder=2)
    for i, o in enumerate(order):
        ax.text(o[1] + 0.25, i, f"{o[1]:.1f}% ({o[2]:.3f})", va="center", fontsize=7.2,
                color=st.INK)
    ax.set_xlabel("spread (% of the Becke $|P_{\\rm frz}|$)")
    ax.set_xlim(0, max(o[1] for o in order) * 1.22)
    st.tidy(ax)
    fig.tight_layout()
    f = os.path.join(OUT, "fig2_scheme_sensitivity.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.03)
    return f


def fig3(windows):
    """P2 的主图：可证屏蔽**为什么不划算**。只用通过争用闸门的样本。

    windows = [(窗口标签, rows), ...]。正文报的是两个独立时间窗（33 对，无一更快），
    图只画第一个窗就等于替正文少报一个对本方不利的数——09-30 那版正是如此：
    第二次窗口跑出来后一直没并进来。

    (a) 墙钟 vs 实际评估的 far 点对数，exact 与"精度可用的那一档"用连线成对；
    (b) 保留的 far 点对比例 vs 实际误差，把论文需要的 1e-6 kcal/mol 画成一条带。

    标题与 §6 同步：这是**争用闸门**（采样瞬间外部可运行任务数为 0），不是"机器空载"。
    那句话在正文里已经撤回，图上的字必须一起撤回。
    """
    good = []
    for label, rows in windows:
        ok = [r for r in rows if all(v["valid_timing"] for v in r["runs"].values())]
        print(f"  窗口 {label}: 通过争用闸门 {len(ok)}/{len(rows)}")
        for r in ok:
            r = dict(r); r["_win"] = label
            good.append(r)
    if len(good) < 2:
        sys.exit(f"通过争用闸门的样本只有 {len(good)} 个，不出图（宁可不出，也别出错图）")
    n_win = len({r["_win"] for r in good})
    st.rc()
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.6, 3.2))
    mark = {0: ("o", st.BLUE), 1: ("s", st.ORANGE)}
    # 同一体系在两个窗口里同色同形，只换线型：多加一种形状会让读者把"第二次测量"
    # 读成第三个体系。空心=归档窗口，实心=重跑窗口。
    order = sorted({r["_win"] for r in good})
    for wi, wlabel in enumerate(order):
        ls = "-" if wi == 0 else "--"
        for lvl in (0, 1):
            sub = sorted([r for r in good if r["level"] == lvl and r["_win"] == wlabel],
                         key=lambda r: r["runs"]["exact"]["pointpairs_far"])
            # 以前这里 `if len(sub) < 2: continue`——单个点的子集不连线，但它也是通过
            # 争用闸门的样本，跳过就等于图上少一个体系、正文的"11 个全画"变成假话。
            # 线型对单点无害（画不出线段而已），所以不再跳过。
            if not sub:
                continue
            m, c = mark[lvl]
            axA.plot([r["runs"]["exact"]["pointpairs_far"] for r in sub],
                     [r["runs"]["exact"]["wall_s"] for r in sub], m + ls, color=c,
                     mfc="none" if wi == 0 else c, label=f"exact, level {lvl}, {wlabel}")
            axA.plot([r["runs"]["tau1e-12"]["pointpairs_evaluated"] for r in sub],
                     [r["runs"]["tau1e-12"]["wall_s"] for r in sub], m + ls, color=c,
                     mew=1.1, label=f"screened 1e-12, level {lvl}, {wlabel}")
            for r in sub:                          # 同一体系：功变少、时间变多
                axA.plot([r["runs"]["exact"]["pointpairs_far"],
                          r["runs"]["tau1e-12"]["pointpairs_evaluated"]],
                         [r["runs"]["exact"]["wall_s"], r["runs"]["tau1e-12"]["wall_s"]],
                         ls, color=c, lw=.8, alpha=.5, zorder=0)
    axA.set_xscale("log"); axA.set_yscale("log")
    axA.set_xlabel("far point pairs actually evaluated")
    axA.set_ylabel("wall clock (s)")
    st.panel(axA, "a", "Cost vs pairs")
    st.tidy(axA)

    for r in good:
        for tau, v in r["runs"].items():
            if tau == "exact" or v["abs_dE_kcal"] is None:
                continue
            axB.plot(v["abs_dE_kcal"], 100.0 * v["work_frac_evaluated"],
                     mark[r["level"]][0], color=mark[r["level"]][1], ms=5,
                     alpha=.85)
    axB.axvspan(1e-7, 1e-6, color=st.GREEN, alpha=.12, lw=0)
    axB.set_xscale("log"); axB.set_xlabel("actual error (kcal/mol)")
    axB.set_ylabel("far pairs still evaluated (%)")
    st.panel(axB, "b", "Retained fraction")
    st.tidy(axB)
    fig.tight_layout()
    f = os.path.join(OUT, "fig3_screening_cost.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.03)
    return f


# ---------------------------------------------------------------------------
# 图 4 · 结合能锚点的两条核对线。
#
# 为什么值得多这一张图：§3.2 与 §4.2 现在各有一张数字表（四级阶梯对 DFT、两个程序的
# 残差），读者要自己在两张表之间来回核对"到底是泛函偏了还是参考偏了"。一张图把
# "随基组动的幅度" 与 "跨程序残差的幅度" 放进同一个量级比较里，结论就自明了：
# 基组效应比两程序之差大两个数量级，所以本文不据结合能判泛函。
#
# 数据来源纪律（照 fig3 的做法）：点位置全部从**被论文点名的 stdout** 里现读，
# 并与同一文件自带的汇总表交叉比对；任一体系缺档、或两处读数不合，就拒绝出图。
# 归档抬头里那些手写的引文不当数据源。
# ---------------------------------------------------------------------------
LADDER = [("6-31G*", "evidence/ccsdt/20261003T0652Z_snnu_cp_rebuild_631.out"),
          ("aug-cc-pVDZ", "evidence/ccsdt/20261003T0736Z_stepm_dimers_ghostcp_avdz_local.out")]
XCHECK = "evidence/ccsdt/20261003T0752Z_orca_crosscheck_ghostcp.out"
# 泛函那侧的反泊松列。2026-10-03 起改读这一份：以前 fig4/fig5 的 dcp 取自
# logs/step_h_l2cp.json，而那份侧车是 2026-09-28 在 PySCF 2.14.0 上跑的，与其余五行（<CLUSTER>，
# 2.12.1）不同环境。版本才是变量这件事由 evidence/l2cp/cp_version_probe.py 单变量核过。
CP2121 = "evidence/l2cp/20261003T0907Z_wsl2121-cp_levels.out"


def parse_cp2121(level):
    """{system: 反泊松 dE_int (kcal/mol)}，只认生产 counterpoise() 那一列。"""
    rows, lvl = {}, None
    for line in _verbatim(CP2121).splitlines():
        m = re.match(r"== BASIS=(\S+) LEVEL=(\d) ==", line)
        if m:
            if m.group(1) != "6-31g*":
                raise SystemExit("反泊松档里出现了预期外的基组：%s" % m.group(1))
            lvl = int(m.group(2))
            continue
        m = re.match(r"\s+(\S+)\s+nao=\s*\d+\s+dcp\(生产\)=([-+]?\d+\.\d+)", line)
        if m and lvl == level and m.group(1) in SYS_EN:
            rows[m.group(1)] = float(m.group(2))
    missing = [s for s in SYSTEMS if s not in rows]
    if missing:
        raise SystemExit("fig4/fig5: level=%d 的反泊松缺 %s，宁可不出图"
                         % (level, "、".join(missing)))
    return rows

NLCTAB = "evidence/orca_widen/cross_program_table.txt"
SYS_EN = {"水二聚体": "water", "氨二聚体": "ammonia", "甲烷二聚体": "methane"}
SYS_COL = {"水二聚体": "#2b6cb0", "氨二聚体": "#2f855a", "甲烷二聚体": "#b7791f"}
SYSTEMS = ("水二聚体", "氨二聚体", "甲烷二聚体")
RUNGS = (("MP2", "frozen"), ("CCSD", "frozen"), ("CCSD(T)", "frozen"), ("CCSD(T)", "all"))


def _read(rel):
    p = os.path.join(ROOT, rel.replace("/", os.sep))
    if not os.path.exists(p):
        raise SystemExit("fig4: 被引工件缺失 -> %s" % rel)
    return open(p, encoding="utf-8", errors="replace").read()


def parse_ladder(rel):
    """明细块与文件自带的汇总表都读，然后比对；不合就抛，不出图。"""
    txt = _read(rel)
    rows, name, conv = {}, None, None
    for line in txt.splitlines():
        m = re.match(r"== Step M . (\S+?) CCSD", line)
        if m:
            name, conv = m.group(1), None
            continue
        m = re.match(r"\s*--- (frozen\(cores\)|all-electron)\s", line)
        if m:
            conv = "frozen" if m.group(1).startswith("frozen") else "all"
            continue
        m = re.match(r"\s+(MP2|CCSD|CCSD\(T\))\s+[-+]?\d+\.\d+\s+[-+]?\d+\.\d+\s+([-+]?\d+\.\d+)", line)
        if m and name and conv:
            rows.setdefault(name, {}).setdefault(conv, {})[m.group(1)] = float(m.group(2))
    summ = {}
    for line in txt.splitlines():
        m = re.match(r"\s+(水二聚体|氨二聚体|甲烷二聚体)\s+([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)"
                     r"\s+([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)", line)
        if m:
            summ[m.group(1)] = dict(zip(("MP2", "CCSD", "CCSD(T)", "all"),
                                        (float(x) for x in m.groups()[1:])))
    bad = []
    for s in SYSTEMS:
        if s not in rows or s not in summ:
            bad.append("%s 在两处之一缺席（明细 %s / 汇总 %s）"
                       % (s, s in rows, s in summ))
            continue
        for key, conv_w, meth in (("MP2", "frozen", "MP2"), ("CCSD", "frozen", "CCSD"),
                                  ("CCSD(T)", "frozen", "CCSD(T)"),
                                  ("all", "all", "CCSD(T)")):
            got = rows[s].get(conv_w, {}).get(meth)
            if got is None:
                bad.append("%s %s/%s 无明细行" % (s, conv_w, meth))
            elif abs(got - summ[s][key]) > 1e-3:
                # 汇总表自己只有三位小数（明细 -4.8225 对汇总 -4.823），所以这道核对的分辨率
                # 是 1e-3 而不是更高。它防的是拿错约定/搬错行那一类，不防末位舍入。
                bad.append("%s %s: 明细 %.4f 与汇总 %.4f 不合" % (s, key, got, summ[s][key]))
    if bad:
        raise SystemExit("fig4: %s 交叉比对失败 ->\n  " % rel + "\n  ".join(bad))
    return rows


def parse_xcheck(rel):
    out = []
    for line in _read(rel).splitlines():
        # The corrected cross-check prints nine columns (counterpoise and uncorrected, each
        # with its own reference and difference) and labels the rungs "frozen"/"all". Only the
        # counterpoise triple is plotted here; an "n/a" in the reference column makes the row
        # unmatched, and the count check below turns that into a refusal rather than a shorter
        # panel.
        m = re.match(r"\s+(\S+二聚体)\s+(\S+)\s+(frozen|all)\s+([-+]?\d+\.\d+)\s+"
                     r"([-+]?\d+\.\d+)\s+([+-]?\d+\.\d+)", line)
        if m:
            out.append((m.group(1), m.group(2), m.group(3),
                        float(m.group(4)), float(m.group(5)), float(m.group(6))))
    if len(out) != 8:
        raise SystemExit("fig4: 跨程序汇总表读到 %d 行，应为 8" % len(out))
    return out


def parse_nlc(rel):
    out = []
    for line in _read(rel).splitlines():
        m = re.match(r"^(\S.*?)\s+(\d+)\s+(\d+)\s+([-+]?\d+\.\d+)\s+([-+]?\d+\.\d+)\s+(\d+\.\d+)\s+"
                     r"(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*$", line)
        if m:
            out.append((m.group(1).strip(), float(m.group(7))))
    if len(out) != 8:
        raise SystemExit("fig4: 非局域项跨程序表读到 %d 行，应为 8" % len(out))
    return out


def _yframe(ax, vals, steps=(0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0)):
    """Pad the vertical range by hand and put the topmost labelled tick inside the frame.

    Two author complaints on 2026-11-01: the upper curve sat on the top spine, and panel
    (a) read as if its highest tick label had gone missing.  Autoscale gives ~5% headroom
    and lets the top tick land wherever it likes, so both happen by default.  Here the
    headroom is fixed, the reference line is part of the range (it used to be glued to the
    bottom spine), and a tick that would touch the top edge is dropped instead.

    The step comes from the 1-2-5 family and is the one that lands nearest five ticks:
    a 0.25 step makes one panel print "-2.50" while its neighbour prints "-4.5", and the
    author reads that as two different figures.
    """
    lo, hi = min(vals), max(vals)
    rng = (hi - lo) or abs(hi) or 1.0
    top, bot = hi + 0.13 * rng, lo - 0.09 * rng
    span = top - bot
    cands = [s for s in steps if 2.0 <= span / s <= 8.0] or list(steps)
    step = min(cands, key=lambda s: abs(span / s - 5.0))
    first = math.ceil(round(bot / step, 9)) * step
    ticks = []
    t = first
    while t <= top + 1e-9:
        ticks.append(round(t, 10))
        t += step
    while len(ticks) > 2 and top - ticks[-1] < 0.04 * span:
        ticks.pop()
    ax.set_ylim(bot, top)
    ax.set_yticks(ticks)


def _refline(ax, y, fmt="%.2f"):
    """The functional's value as a dotted rule with its number above the rule's right end.

    The number used to sit above the rule's left end, which is exactly where the MP2 point
    and the rising dashed curve are (author, 2026-11-01: "DFT 那几个字压着折线了").  Opus
    suggested hanging it on the right spine instead; that was measured and dropped, because
    in the one-row geometry the inter-panel gap is 0.53 in while a spine-hung number plus the
    neighbour's tick labels need 0.65 in - the number of one panel landed on top of the y-axis
    labels of the next.  Inside, above the rule's right end, is clear in both geometries and
    is the same treatment in both figures.
    """
    ax.axhline(y, color=st.ORANGE, ls=":", lw=1.3, zorder=3)
    ax.annotate(fmt % y, xy=(0.985, y), xycoords=ax.get_yaxis_transform(),
                xytext=(0, 2.2), textcoords="offset points",
                ha="right", va="bottom", fontsize=6.4, color=st.ORANGE)


def fig4(ladders, xc, nlc, dft):
    from matplotlib.lines import Line2D
    st.rc()
    systems = ("水二聚体", "氨二聚体", "甲烷二聚体")
    # 图标题是一句可证伪的话，所以让生成器自己先核一遍。核的内容在 2026-10-03 换过一次：
    # 旧标题主张"每个体系上基组跨度都大于泛函偏差"，而鬼函数修正之后这个说法在数据上反了
    # （比值由生成器自己打印，不在这里抄）。现在这张图主张的是"两个幅度同量级，所以谁也不能
    # 把对方注销"，于是守卫核的是比值必须落在20 倍以内——超出就拒绝把两者画在同一张
    # 并排比较里，因为那时它们根本不可比。
    ratios = []
    for cn in systems:
        span = abs(ladders[1][1][cn]["frozen"]["CCSD(T)"]
                   - ladders[0][1][cn]["frozen"]["CCSD(T)"])
        dev = abs(dft[cn] - ladders[0][1][cn]["frozen"]["CCSD(T)"])
        if not 0.05 <= span / dev <= 20.0:
            raise SystemExit("fig4: %s 上基组跨度 %.3f 与泛函偏差 %.3f 相差超过 20 倍 "
                             "(x%.2f)，把它们并排比较不成立" % (SYS_EN[cn], span, dev, span / dev))
        ratios.append(span / dev)
        print("  fig4 标题核验 %-9s 基组跨度 %.3f / 泛函偏差 %.3f = %.2f"
              % (SYS_EN[cn], span, dev, span / dev))
    # 2026-10-25: split the composite into two independent figures.  The five
    # panels answer two different questions (basis-set ladder vs cross-program
    # check), and one 3+2 float forced either portrait panels or a 0.31 in gap.
    # Figure 3 = the three ladders; Figure 4 = the two checks.
    xs = list(range(len(RUNGS)))

    # 2026-10-30 作者反馈：图例塞在第 4 格"右下角"像块补丁；每个子图那条 0 线在数据全在
    # 同侧时没有任何信息量。改成 (a)(b) 上排、(c) 整行跨栏，图例做成整图页脚；
    # 0 线只在数据跨越 0 的面板上画（甲烷那格），其余面板不画。
    # 2026-11-01 作者反馈：1x3 太扁，改倒品字。三格用 add_axes 手摆而不是 gridspec——
    # 4 列 gridspec 里下格居中会把上两格的间距压成 1/4 栏，(b) 的刻度标签会顶到 (a) 的
    # 右框上。手摆能保证三格等宽、下格真正居中、上两格之间留得下刻度标签。
    # 2026-11-01 作者反馈：1x3 太扁，试排倒品字（上两下一）。两种版式都走同一套 _yframe /
    # _refline，所以换版式不动任何数据；版式留给作者二选一，FIG3_LAYOUT=pyramid 出倒品字。
    # Opus 同日评审建议留 1x3：跨面板比形状不该逼读者上下扫视。
    pyramid = os.environ.get("FIG3_LAYOUT", "row") == "pyramid"
    if pyramid:
        size = (6.2, 4.35)
        rects = [(0.115, 0.615, 0.360, 0.280), (0.565, 0.615, 0.360, 0.280),
                 (0.340, 0.175, 0.360, 0.280)]
    else:
        size = (7.0, 2.9)
        rects = [(0.075, 0.285, 0.254, 0.615), (0.406, 0.285, 0.254, 0.615),
                 (0.736, 0.285, 0.254, 0.615)]
    fig = plt.figure(figsize=size)
    axes_by = [fig.add_axes(r) for r in rects]
    for si, cn in enumerate(systems):
        ax = axes_by[si]
        ys_all = []
        for bi, (basis, rows) in enumerate(ladders):
            ys = [rows[cn][conv][meth] for meth, conv in RUNGS]
            ys_all.extend(ys)
            ax.plot(xs, ys, "-o" if bi == 0 else "--s", color=SYS_COL[cn], ms=4.2, lw=1.3)
        _refline(ax, dft[cn])
        _yframe(ax, ys_all + [dft[cn]])
        ax.set_xlim(-0.18, len(RUNGS) - 1 + 0.18)
        if min(ys_all) < 0 < max(ys_all):
            ax.axhline(0, color=st.INK, lw=0.6)
        ax.set_xticks(xs)
        ax.set_xticklabels(["MP2", "CCSD", "CC(T)\nfc", "CC(T)\nae"])
        st.panel(ax, "abc"[si], "%s dimer" % SYS_EN[cn].capitalize())
        if si == 0:
            ax.set_ylabel("$\\Delta E_{\\rm CP}$")
        st.tidy(ax)
    fig.legend(handles=[Line2D([], [], color="0.35", marker="o", ls="-"),
                        Line2D([], [], color="0.35", marker="s", ls="--"),
                        Line2D([], [], color=st.ORANGE, ls=":")],
               labels=["6-31G* (solid)", "aug-cc-pVDZ (dashed)",
                       "ωB97X-V level 2 (dotted)"],
               loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.015),
               handlelength=2.0, columnspacing=1.8)
    f3 = os.path.join(OUT, "fig4a_small_dimer_ladders.png")
    fig.savefig(f3, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)

    # 两条跨程序核对线，各自单位、各自一条通过线。单独成一图，不再和梯子挤在一张。
    fig = plt.figure(figsize=(6.5, 2.9))
    gs = fig.add_gridspec(1, 2, wspace=0.32, left=0.14, right=0.985,
                          top=0.90, bottom=0.17)
    ax2 = fig.add_subplot(gs[0, 0])
    short = {"water dimer": "water", "ammonia dimer": "ammonia", "methane dimer": "methane",
             "benzene...water": "Bz...H2O", "benzene...ammonia": "Bz...NH3",
             "benzene...methane": "Bz...CH4", "benzene dimer (A)": "Bz dimer A",
             "benzene dimer (B)": "Bz dimer B"}
    ax2.barh([short.get(n, n) for n, _ in nlc][::-1], [r for _, r in nlc][::-1],
             color=st.BLUE, height=0.58, edgecolor="none", zorder=2)
    ax2.axvline(1.0, color=st.ORANGE, ls="--", lw=1.0, zorder=3)
    ax2.set_xlabel("|$\\Delta$| (%)")
    ax2.set_xlim(0, 1.18)
    st.panel(ax2, "a", "NLC deviation")
    st.tidy(ax2)

    ax3 = fig.add_subplot(gs[0, 1])
    SYS1 = {"water": "W", "ammonia": "A", "methane": "M"}
    lab = ["%s %s %s" % (SYS1.get(SYS_EN.get(s, s), SYS_EN.get(s, s)),
                         "631" if b.startswith("6-31") else "avdz",
                         "fc" if c == "frozen" else "ae") for s, b, c, _, _, _ in xc]
    ax3.barh(lab[::-1], [1000 * abs(d) for *_, d in xc][::-1],
             color=st.SLATE, height=0.58, edgecolor="none", zorder=2)
    ax3.axvline(1.0, color=st.ORANGE, ls="--", lw=1.0, zorder=3)
    ax3.set_xlabel("|$\\Delta$| ($10^{-3}$)")
    ax3.set_xlim(0, 1.2)
    st.panel(ax3, "b", "ORCA anchor")
    st.tidy(ax3)
    f4 = os.path.join(OUT, "fig4b_cross_program_checks.png")
    fig.savefig(f4, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return f3, f4



# ---------------------------------------------------------------------------
# 图 5：六个体系上"基组跨度 vs 泛函偏差"两列并置与它们的比值。图 4 的那句话，从三个
# 氢键体系扩到六个。
# 纪律与 fig4 相同且更硬一点：点值只从被论文点名的归档里现取（归档抬头是手写的，
# 不当数据源），并且脚本自己先核这句话——任一体系不成立就拒绝出图。
# ---------------------------------------------------------------------------
PI_LADDER = [("6-31G*", "evidence/ccsdt/20261003T0652Z_snnu_cp_rebuild_631.out"),
             ("aug-cc-pVDZ", "evidence/ccsdt/20261003T0758Z_snnu_pi_three_avdz_ghostcp.out")]
PI_DFT_L2 = ["evidence/ccsdt/20261002T0528Z_snnu_benzene_dft_cp.out",
             "evidence/ccsdt/20261002T0620Z_snnu_benzene_methane_l2.out"]
PI_SYS = ("苯-水", "苯-氨", "苯-甲烷")
PI_EN = {"苯-水": "benzene-water", "苯-氨": "benzene-ammonia", "苯-甲烷": "benzene-methane"}
PI_COL = {"苯-水": "#2b6cb0", "苯-氨": "#2f855a", "苯-甲烷": "#b7791f"}


def _verbatim(rel):
    """归档抬头里那些手写数字不当数据源：只读 `--- verbatim output follows ---` 之后。"""
    parts = _read(rel).split("--- verbatim output follows ---")
    if len(parts) < 2:
        raise SystemExit("fig5: %s 里没有 verbatim 分隔行，拒绝把抬头当数据" % rel)
    return parts[-1]


def _detail_rows(txt):
    """按块跟踪 (体系, 约定)；块分隔行一律重置上下文。

    这条重置是必须的：<CLUSTER> 那批归档的 runner stdout 里也打印同形状的五行
    （方法、两个能量、差值、秒数），不重置就会把绝对能量当差值读进来。
    """
    name = conv = None
    rows = {}
    for line in txt.splitlines():
        if re.match(r"^\s*(#####|=====)", line) or line.startswith("== Step M"):
            name, conv = None, None
        m = re.match(r"== Step M . (\S+?) CCSD", line)
        if m:
            name, conv = m.group(1), None
            continue
        m = re.match(r"\s*--- (frozen\(cores\)|all-electron)", line)
        if m:
            conv = "frozen" if m.group(1).startswith("frozen") else "all"
            continue
        m = re.match(r"\s+(MP2|CCSD|CCSD\(T\))\s+[-+]?\d+\.\d+\s+[-+]?\d+\.\d+\s+([-+]?\d+\.\d+)\s+\d", line)
        if m and name and conv:
            rows.setdefault(name, {}).setdefault(conv, {})[m.group(1)] = float(m.group(2))
    return rows


def parse_pi_ladder():
    out = []
    for basis, rel in PI_LADDER:
        txt = _read(rel)
        rows = _detail_rows(_verbatim(rel))
        missing = ["%s/%s/%s" % (s, c, m) for s in PI_SYS for c in ("frozen", "all")
                   for m in ("MP2", "CCSD", "CCSD(T)")
                   if rows.get(s, {}).get(c, {}).get(m) is None]
        if missing:
            raise SystemExit("fig5: %s 明细缺 %s" % (rel, ", ".join(missing)))
        # 第二表示交叉核对：只认 runner stdout 那一段（明细块之前的行）。
        # 两者必须切开，否则"交叉核对"读的其实就是明细块本身——那是自证，不是核对。
        body = txt.split("--- verbatim output follows ---")[-1]
        mk = re.search(r"^\s*(?:#####|=====)", body, re.M)
        stdout_part = body[:mk.start()] if mk else ""
        vals = [float(x) for x in re.findall(
            r"CCSD\(T\)\s+[-+]?\d+\.\d+\s+[-+]?\d+\.\d+\s+([-+]?\d+\.\d+)\s+\d", stdout_part)]
        want = []
        for s in PI_SYS:
            want += [rows[s]["frozen"]["CCSD(T)"], rows[s]["all"]["CCSD(T)"]]
        if vals:
            if len(vals) != len(want) or any(abs(a - b) > 5e-4 for a, b in zip(vals, want)):
                raise SystemExit("fig5: %s 的 stdout 行与明细块不合 -> %s vs %s"
                                 % (rel, vals, want))
            print("  fig5 交叉核对 %-11s stdout 与明细块一致（%d 个数）" % (basis, len(vals)))
        else:
            print("  fig5 提示：%s 的 stdout 段没有值行，本档只用明细块（不静默）" % rel)
        out.append((basis, rows))
    return out


def parse_pi_dft():
    got = {}
    for rel in PI_DFT_L2:
        lvl = None
        for line in _verbatim(rel).splitlines():
            m = re.match(r"== .*LEVEL=(\d)", line)
            if m:
                lvl = int(m.group(1))
                continue
            m = re.match(r"LEVEL=(\d)\s+(\S+)\s+nao=\s*\d+\s+DFT=\s*([+-]?\d+\.\d+)", line)
            if m:
                lvl, name, val = int(m.group(1)), m.group(2), float(m.group(3))
                if lvl == 2 and name in PI_SYS:
                    got[name] = val
                continue
            m = re.match(r"\s*(\S+)\s+nao=\s*\d+\s+DFT=\s*([+-]?\d+\.\d+)", line)
            if m and lvl == 2 and m.group(1) in PI_SYS:
                got[m.group(1)] = float(m.group(2))
    missing = [s for s in PI_SYS if s not in got]
    if missing:
        raise SystemExit("fig5: DFT level-2 缺 %s" % ", ".join(missing))
    return got


def fig5(pi_ladders, pi_dft, hb_ladders, hb_dft):
    from matplotlib.lines import Line2D
    st.rc()
    # 一、先核这句话本身，六个体系全过才画。
    rows6 = []
    for cn in SYSTEMS:
        span = abs(hb_ladders[1][1][cn]["frozen"]["CCSD(T)"]
                   - hb_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        dev = abs(hb_dft[cn] - hb_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        rows6.append((SYS_EN[cn], span, dev))
    for cn in PI_SYS:
        span = abs(pi_ladders[1][1][cn]["frozen"]["CCSD(T)"]
                   - pi_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        dev = abs(pi_dft[cn] - pi_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        rows6.append((PI_EN[cn], span, dev))
    ratios6 = []
    for nm, span, dev in rows6:
        r = span / dev
        if not 0.05 <= r <= 20.0:
            raise SystemExit("fig5: %s 上基组跨度 %.3f 与泛函偏差 %.3f 相差超过两个数量级 "
                             "(x%.2f)，六个体系并排比较不成立" % (nm, span, dev, r))
        ratios6.append(r)
        print("  fig5 核验 %-15s span %.3f / dev %.3f = %.2f" % (nm, span, dev, r))

    fig = plt.figure(figsize=(6.2, 6.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0], hspace=0.42, wspace=0.40,
                          left=0.14, right=0.97, top=0.955, bottom=0.155)
    PIT = {"benzene-water": "Bz···H$_2$O", "benzene-ammonia": "Bz···NH$_3$",
           "benzene-methane": "Bz···CH$_4$"}
    xs = list(range(len(RUNGS)))
    for si, cn in enumerate(PI_SYS):
        ax = fig.add_subplot(gs[si // 2, si % 2])
        ys_all = []
        for bi, (basis, rows) in enumerate(pi_ladders):
            ys = []
            for meth, conv in RUNGS:
                nm2 = cn
                ys.append(rows[nm2][conv][meth])
            ys_all.extend(ys)
            ax.plot(xs, ys, "-o" if bi == 0 else "--s", color=PI_COL[cn], ms=3.4, lw=1.1,
                    mec="white", mew=0.6)
        _refline(ax, pi_dft[cn])
        _yframe(ax, ys_all + [pi_dft[cn]])
        # 零线只在数据跨越 0 时才有信息量；数据全在同侧时不画（作者 2026-10-30 反馈）。
        if min(ys_all) < 0 < max(ys_all):
            ax.axhline(0, color=st.INK, lw=0.6)
        ax.set_xticks(xs)
        ax.set_xticklabels(["MP2", "CCSD", "CC(T)\nfc", "CC(T)\nae"])
        st.panel(ax, "abcd"[si], PIT.get(PI_EN[cn], PI_EN[cn]))
        if si == 0:
            ax.set_ylabel("$\\Delta E_{\\rm CP}$")
        st.tidy(ax)

    axb = fig.add_subplot(gs[1, 1])
    BOT = {"water dimer": "water", "ammonia dimer": "ammonia",
           "methane dimer": "methane", "benzene...water": "Bz···H$_2$O",
           "benzene-water": "Bz···H$_2$O", "benzene...ammonia": "Bz···NH$_3$",
           "benzene-ammonia": "Bz···NH$_3$", "benzene...methane": "Bz···CH$_4$",
           "benzene-methane": "Bz···CH$_4$"}
    lab = [BOT.get(nm, nm) for nm, _, _ in rows6]
    span = [s for _, s, _ in rows6]
    dev = [d for _, _, d in rows6]
    y = range(len(lab))
    h = 0.34
    axb.barh([i + h / 2 for i in y], span, height=h, color=st.BLUE, edgecolor="none",
             zorder=2, label="correlated reference (6-31G* → aug)")
    axb.barh([i - h / 2 for i in y], dev, height=h, color=st.ORANGE, edgecolor="none",
             zorder=2, label="DFT vs correlated (6-31G*)")
    for i, (s, d) in enumerate(zip(span, dev)):
        axb.text(s + 0.035, i + h / 2, "%.2f" % s, va="center", fontsize=6.9, color=st.BLUE)
        axb.text(d + 0.035, i - h / 2, "%.2f" % d, va="center", fontsize=6.9, color=st.ORANGE)
    axb.set_yticks(list(y))
    axb.set_yticklabels(lab)
    axb.set_xlim(0, 1.62)
    axb.set_xlabel("kcal/mol")
    st.panel(axb, "d", "Six complexes")
    st.tidy(axb)
    axr = axb.twinx()
    axr.set_ylim(axb.get_ylim())
    axr.set_yticks(list(y))
    # 2026-11-12 审计项：一位小数把氨的 0.07 印成 ×0.1，与正文 "0.07 to 1.11" 不符。
    # 两位小数与正文同口径；数据与绘图逻辑不动。
    axr.set_yticklabels(["×%.2f" % (s / d) for s, d in zip(span, dev)])
    axr.tick_params(axis="y", length=0, pad=2.0, labelsize=6.9, colors=st.SLATE)
    for sp in axr.spines.values():
        sp.set_visible(False)
    axr.annotate("span/dev", xy=(1.0, 1.0), xycoords="axes fraction", xytext=(0, 2),
                 textcoords="offset points", ha="right", va="bottom", fontsize=6.7,
                 color=st.SLATE)
    # 线型键与 (d) 的条形键都放到整图页脚：放在子图里会压住零线或突出到下边界外。
    from matplotlib.patches import Patch
    fig.legend(handles=[Line2D([], [], color="0.35", marker="o", ls="-"),
                        Line2D([], [], color="0.35", marker="s", ls="--"),
                        Line2D([], [], color=st.ORANGE, ls=":"),
                        Patch(facecolor=st.BLUE, edgecolor="none"),
                        Patch(facecolor=st.ORANGE, edgecolor="none")],
               labels=["6-31G* (solid)", "aug-cc-pVDZ (dashed)",
                       "ωB97X-V level 2 (dotted rule)",
                       "reference basis move", "DFT deviation"],
               loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.005),
               handlelength=1.8, columnspacing=2.2)
    # 同一原因：六体系的比值结论在正文里，图内不再放多行 suptitle。
    f = os.path.join(OUT, "fig5_six_system_spans.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.05)
    return f



def toc_graphic(pi_ladders, pi_dft, hb_ladders, hb_dft):
    """ACS 投稿要的 TOC/abstract graphic：3.25 x 1.75 in，一张图讲一句话。

    数据走 fig5 的同一条路（现读被引归档 + 同一句可证伪的话），只是换版面：
    在这个尺寸里能读的只有散点——横轴泛函偏差、纵轴基组跨度、对角线以上即本文主张。
    """
    rows = []
    for cn in SYSTEMS:
        span = abs(hb_ladders[1][1][cn]["frozen"]["CCSD(T)"]
                   - hb_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        dev = abs(hb_dft[cn] - hb_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        rows.append((SYS_EN[cn], span, dev))
    for cn in PI_SYS:
        span = abs(pi_ladders[1][1][cn]["frozen"]["CCSD(T)"]
                   - pi_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        dev = abs(pi_dft[cn] - pi_ladders[0][1][cn]["frozen"]["CCSD(T)"])
        rows.append((PI_EN[cn], span, dev))
    for nm, span, dev in rows:
        if not 0.05 <= span / dev <= 20.0:
            raise SystemExit("toc: %s 上 span %.3f 与 dev %.3f 相差超过两个数量级，"
                             "与 fig5/正文的主张不符" % (nm, span, dev))
    fig = plt.figure(figsize=(3.25, 1.75))
    # 画布本身就是 ACS 要的 3.25 x 1.75 in，存盘不再 tight：tight 会把画布撑到 2.1:1，
    # 超出规定的 1.86:1，投稿系统按宽度缩放后图里的小字就掉到 5 pt 以下。
    ax = fig.add_axes([0.155, 0.205, 0.825, 0.575])
    lim = 1.58
    ax.plot([0, lim], [0, lim], "--", color="0.55", lw=0.8)
    ax.text(0.04, 1.46, "equal size:\nneither term is\nthe other's error",
            fontsize=5.0, color="0.4", va="top", ha="left")
    for nm, span, dev in rows:
        ax.plot(dev, span, "o", ms=3.6, color=st.BLUE, mec="white", mew=0.4)
    # 左侧留白的点标签靠右写，靠右的三个点标签靠左写：旧版把 benzene-methane 写到画布外，
    # 存图时被裁掉半截。
    LEFT = {"benzene-ammonia", "benzene-methane", "water"}
    for nm, span, dev in rows:
        if nm in LEFT | {"methane"}:
            right = nm not in LEFT
            ax.annotate(nm, (dev, span), fontsize=5.0, color="0.25",
                        xytext=(4 if right else -4, -1), textcoords="offset points",
                        ha="left" if right else "right", va="center",
                        bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xlabel("functional deviation at 6-31G* (kcal/mol)", fontsize=5.6, labelpad=2)
    ax.set_ylabel("reference move,\n1 basis (kcal/mol)", fontsize=5.4, labelpad=2)
    ax.tick_params(labelsize=5.2, length=2.2, pad=1.5)
    st.tidy(ax)
    worst_toc = max(max(s / d for _, s, d in rows),
                    1.0 / min(s / d for _, s, d in rows))
    fig.suptitle("VV10 pair attribution: the reference's basis move and the functional's\n"
                 "deviation stay within %.0fx, so fixed-basis binding verdicts are unearned"
                 % worst_toc, fontsize=5.8, y=0.975)
    f = os.path.join(OUT, "toc_graphic.png")
    fig.savefig(f)
    return f


def fig_sw_decomposition():
    """软件文的一张图：一次调用返回什么。

    数据源是软件文 [S2] 点名的那份归档 stdout，不另写数：五个分区（四个 Becke 系
    + 最近原子）各自给出 E_NL、片间项和分块加和残差。三栏分别是"总量不动 /
    片间项随分区动 / 分块和仍等于整算"，正好是包要交付的三件事。
    """
    path = os.path.join(ROOT, "evidence", "recompute",
                        "20260929T010500Z_step1_geomfix.out")
    rows = []
    pat = re.compile(
        r"^\s{2}(?:scheme=)?(?P<scheme>[^\s]+)\s+.*?"
        r"E_nl=\s*(?P<enl>-?\d+\.\d+)kcal.*?"
        r"分块和差=(?P<res>[\d.eE+-]+)Ha.*?"
        r"E_AB=(?P<eab>-?\d+\.\d+)kcal")
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = pat.match(line)
            if m and not m.group("scheme").startswith("("):
                d = {k: (v if k == "scheme" else float(v))
                     for k, v in m.groupdict().items()}
                d["scheme"] = d["scheme"].split("(")[0]
                rows.append(d)
    if not rows:
        raise SystemExit("没有从 %s 解到任何一行，拒绝出图" % path)
    short = {"becke": "Becke", "becke-becke-rad": "Becke-rad",
             "becke-treutler": "Becke-Treutler", "stratmann": "Stratmann",
             "nearest": "nearest"}
    labels = [short.get(r["scheme"], r["scheme"]) for r in rows]
    x = range(len(rows))
    # (d) 第二根外部锚：ORCA 6.0.1 对同一量的相对差，读归档表，不另写数。
    orca_rows = []
    opath = os.path.join(ROOT, "evidence", "orca_widen", "cross_program_table.txt")
    short_sys = {"water dimer": "water", "ammonia dimer": "ammonia",
                 "methane dimer": "methane",
                 "benzene...water": r"Bz$\cdot$H$_2$O",
                 "benzene...ammonia": r"Bz$\cdot$NH$_3$",
                 "benzene...methane": r"Bz$\cdot$CH$_4$",
                 "benzene dimer (A)": "dimer A", "benzene dimer (B)": "dimer B"}
    with open(opath, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = re.split(r"\s{2,}", line.strip())
            if len(parts) == 9 and re.fullmatch(r"\d+", parts[1]):
                orca_rows.append((short_sys.get(parts[0], parts[0]),
                                  float(parts[6])))
    if len(orca_rows) != 8:
        raise SystemExit("ORCA 表解到 %d 行，期望 8 行，拒绝出图" % len(orca_rows))

    fig, axes = plt.subplots(2, 2, figsize=(6.8, 5.2))
    ax = axes[0, 0]
    # 截断坐标轴上的柱会从 0 起画、看起来差很多；这里改画相对 base 常量（本次归档的最小
    # 绝对值，即左下角那栏纵轴的零点）的偏差。
    base = -7.8130
    ax.plot(x, [(r["enl"] - base) * 1000 for r in rows], "o", ms=5,
            color="#2b6cb0")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylabel(r"$\delta E_{\rm NL}$ ($10^{-3}$)")
    ax = axes[0, 1]
    ax.bar(x, [abs(r["eab"]) for r in rows], color="#c05621", width=0.62)
    ax.set_ylabel(r"$|E_{AB}|$")
    ax = axes[1, 0]
    ax.bar(x, [r["res"] for r in rows], color="#4a5568", width=0.62)
    ax.set_yscale("log")
    ax.set_ylabel("residual")
    ax = axes[1, 1]
    xr = range(len(orca_rows))
    ax.bar(xr, [v for _, v in orca_rows], color="#2f855a", width=0.62)
    ax.axhline(1.0, color="k", lw=0.7, ls="--")
    ax.set_xticks(list(xr))
    ax.set_xticklabels([n for n, _ in orca_rows], rotation=35, ha="right",
                       fontsize=6.5)
    ax.set_ylabel(r"$|\Delta|$ (%)")
    panel_titles = ["Nonlocal total", "Pair block", "Residual", "ORCA vs PySCF"]
    for i, a in enumerate(axes.flat):
        if i < 3:
            a.set_xticks(list(x))
            a.set_xticklabels(labels, rotation=20, ha="right", fontsize=7)
        a.tick_params(labelsize=7)
        a.yaxis.label.set_size(8)
        a.text(-0.14, 1.02, "(%s)" % "abcd"[i], transform=a.transAxes,
               fontsize=8.5, va="bottom", ha="left")
        a.text(0.0, 1.02, panel_titles[i], transform=a.transAxes,
               fontsize=8.5, fontweight="bold", va="bottom", ha="left")
    fig.tight_layout(h_pad=1.4, w_pad=1.2)
    f = os.path.join(ROOT, "figs", "fig_sw_decomposition.png")
    fig.savefig(f, dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("读 %d 行；E_NL=%s；E_AB=%s；res=%s"
          % (len(rows), [r["enl"] for r in rows],
             [r["eab"] for r in rows], ["%.2e" % r["res"] for r in rows]))
    return f


def fig_spatial_distance_spectrum(sp_data):
    """WO3 Fig A: real-space E_AB(R) distance spectra & distance-resolved scheme ambiguity."""
    import numpy as np
    st.rc()
    by_en = {s["name_en"]: s for s in sp_data["systems"]}
    edges = np.asarray(sp_data["bin_edges_finite_angstrom"], dtype=float)
    dr = np.diff(edges)  # 0.25 A each for the 40 finite bins
    r_mid = 0.5 * (edges[:-1] + edges[1:])
    n_fin = len(r_mid)

    # Assertions against sidecar consistency
    for s in sp_data["systems"]:
        b0 = np.asarray(s["schemes"]["becke"]["bin_energies_kcal"], dtype=float)
        assert abs(b0.sum() - s["schemes"]["becke"]["e_ab_kcal"]) < 1e-8, s["name_en"]

    rep = [
        ("(H2O)2", "(H$_2$O)$_2$", st.BLUE, "-"),
        ("benzene···H2O", "Bz···H$_2$O", st.ORANGE, "-"),
        ("benzene dimer A", "Bz dimer A", st.GREEN, "--"),
        ("benzene dimer B", "Bz dimer B", "#7b3294", "-."),
    ]
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.8, 3.2))
    for ax in (axA, axB):
        ax.axvspan(0.0, 3.5, color="#ebf4ff", alpha=0.55, zorder=0)
        ax.axvspan(3.5, 5.0, color="#fff5eb", alpha=0.55, zorder=0)
        ax.axvline(3.5, color="0.55", ls=":", lw=0.75, zorder=1)
        ax.axvline(5.0, color="0.55", ls=":", lw=0.75, zorder=1)

    for key, label, col, ls in rep:
        s = by_en[key]
        b = s["schemes"]["becke"]
        density = -np.asarray(b["bin_energies_kcal"][:n_fin]) / dr
        lbl = f"{label} ({b['short_pct']:.0f}% <3.5 Å)"
        axA.plot(r_mid, density, ls=ls, color=col, lw=1.25, label=lbl, zorder=3)

        sp_fam = np.asarray(s["bin_span_family_kcal"][:n_fin]) / dr
        lbl_b = f"{label} ({s['l1_lt_4_5_pct_family']:.1f}% <4.5 Å)"
        axB.plot(r_mid, sp_fam, ls=ls, color=col, lw=1.25, label=lbl_b, zorder=3)

    axA.text(1.75, 0.94, "contact\n(<3.5 Å)", transform=axA.get_xaxis_transform(),
             ha="center", va="top", fontsize=6.8, color=st.SLATE)
    axA.text(4.25, 0.94, "mid", transform=axA.get_xaxis_transform(),
             ha="center", va="top", fontsize=6.8, color=st.SLATE)
    axA.text(7.2, 0.94, "asymptotic (>5.0 Å)", transform=axA.get_xaxis_transform(),
             ha="center", va="top", fontsize=6.8, color=st.SLATE)

    axA.set_xlim(1.0, 9.5)
    axA.set_ylim(0, None)
    axA.set_xlabel(r"Pair separation $R = |\mathbf{r}_i - \mathbf{r}_j|$ (Å)")
    axA.set_ylabel(r"$-dE_{AB}/dR$ (kcal mol$^{-1}$ Å$^{-1}$)")
    st.panel(axA, "a", "Dispersion density spectrum (Becke)")
    st.tidy(axA)
    st.legend(axA, loc="center right", fontsize=6.6)

    axB.set_xlim(1.0, 9.5)
    axB.set_ylim(0, None)
    axB.set_xlabel(r"Pair separation $R = |\mathbf{r}_i - \mathbf{r}_j|$ (Å)")
    axB.set_ylabel(r"$\Delta_{\mathrm{scheme}}\,|dE_{AB}/dR|$ (kcal mol$^{-1}$ Å$^{-1}$)")
    st.panel(axB, "b", "Attribution ambiguity is contact-localized")
    st.tidy(axB)
    st.legend(axB, loc="upper right", fontsize=6.6)

    fig.tight_layout(w_pad=1.6)
    f = os.path.join(OUT, "fig_spatial_distance_spectrum.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return f


def fig_atom_pair_heatmaps(sp_data):
    """WO3 Fig B: 2x2 inter-fragment atom-pair |E_ab| and scheme-span heatmaps."""
    import numpy as np
    st.rc()
    by_en = {s["name_en"]: s for s in sp_data["systems"]}
    targets = [
        ("(H2O)2", "(H$_2$O)$_2$", True),
        ("benzene···H2O", "benzene···H$_2$O", True),
        ("benzene dimer A", "benzene dimer A (parallel-displaced)", False),
        ("benzene dimer B", "benzene dimer B (T-shaped)", False),
    ]

    def atom_labels(syms, idxs):
        counts = {}
        out = []
        for idx in idxs:
            sym = syms[idx]
            counts[sym] = counts.get(sym, 0) + 1
            out.append(f"{sym}{counts[sym]}")
        return out

    fig, axes = plt.subplots(2, 2, figsize=(6.8, 5.5))
    for ax, (key, title, annotate_cells), letter in zip(axes.flat, targets, "abcd"):
        s = by_en[key]
        mat = -np.asarray(s["schemes"]["becke"]["e_atom_inter_kcal"], dtype=float)
        span_mat = np.asarray(s["atom_pair_span_family_kcal"], dtype=float)
        f0, f1 = s["fragments"]
        assert mat.shape == (len(f0), len(f1))
        assert abs(-mat.sum() - s["schemes"]["becke"]["e_ab_kcal"]) < 1e-8

        im = ax.imshow(mat, cmap="Blues", aspect="auto", vmin=0.0,
                       vmax=max(float(mat.max()), 1e-3))
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.ax.tick_params(labelsize=6.4)
        if letter in ("b", "d"):
            cbar.set_label(r"$-E_{ab}$ (kcal/mol)", fontsize=7.0)

        l0 = atom_labels(s["symbols"], f0)
        l1 = atom_labels(s["symbols"], f1)
        if annotate_cells:
            thresh = 0.55 * float(mat.max())
            for i in range(mat.shape[0]):
                for j in range(mat.shape[1]):
                    val = mat[i, j]
                    sp_val = span_mat[i, j]
                    col = "white" if val > thresh else st.INK
                    txt = f"{val:.3f}\n({sp_val:.3f})" if mat.shape[0] <= 4 else f"{val:.2f}±{sp_val:.2f}"
                    ax.text(j, i, txt, ha="center", va="center", fontsize=5.3 if mat.shape[0] > 4 else 6.2,
                            color=col)
            ax.set_xticks(range(len(l1)))
            ax.set_xticklabels(l1, fontsize=6.6)
            ax.set_yticks(range(len(l0)))
            ax.set_yticklabels(l0, fontsize=6.2 if len(l0) > 6 else 6.6)
        else:
            step = 2
            ax.set_xticks(range(0, len(l1), step))
            ax.set_xticklabels(l1[::step], fontsize=6.0, rotation=35, ha="right")
            ax.set_yticks(range(0, len(l0), step))
            ax.set_yticklabels(l0[::step], fontsize=6.0)
            i_max, j_max = np.unravel_index(np.argmax(span_mat), span_mat.shape)
            ax.set_xlabel(
                f"Frag B | max pair span: {l0[i_max]}–{l1[j_max]} = {span_mat[i_max, j_max]:.3f} kcal/mol",
                fontsize=6.6,
            )

        if key == "benzene···H2O":
            ax.set_xlabel("H$_2$O atoms  (value ± Becke-4 span, kcal/mol)", fontsize=6.6)
        elif key == "(H2O)2":
            ax.set_xlabel("Acceptor/donor H$_2$O (kcal/mol; span in parens)", fontsize=6.6)
        st.panel(ax, letter, f"{title} (span {s['span_family_kcal']:.3f})")
        st.tidy(ax)

    fig.tight_layout(h_pad=1.6, w_pad=1.4)
    f = os.path.join(OUT, "fig_atom_pair_heatmaps.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return f


def fig_multifunc_comparison(mf_data, h_rows):
    """WO3 Fig C: wB97X-V vs wB97M-V vs B97M-V across all 8 S22 complexes."""
    import numpy as np
    st.rc()
    order_names = [
        ("水二聚体", "(H$_2$O)$_2$"),
        ("氨二聚体", "(NH$_3$)$_2$"),
        ("甲烷二聚体", "(CH$_4$)$_2$"),
        ("苯二聚体(A)", "Bz dimer A"),
        ("苯二聚体(B)", "Bz dimer B"),
        ("苯-水", "Bz···H$_2$O"),
        ("苯-氨", "Bz···NH$_3$"),
        ("苯-甲烷", "Bz···CH$_4$"),
    ]
    h_map = {r["name"]: r for r in h_rows}
    mf_map = {(r["xc"], r["name"]): r for r in mf_data["rows"]}
    funcs = [
        ("wb97x_v", r"$\omega$B97X-V (RSH GGA)", st.BLUE),
        ("wb97m_v", r"$\omega$B97M-V (RSH mGGA)", st.ORANGE),
        ("b97m_v", "B97M-V (meta-GGA)", st.GREEN),
    ]

    x = np.arange(len(order_names))
    w = 0.25
    fig, (axA, axB) = plt.subplots(2, 1, figsize=(6.8, 5.2), sharex=True)

    for fi, (xc, lbl, col) in enumerate(funcs):
        offs = (fi - 1) * w
        ratios, spans = [], []
        for nm, _ in order_names:
            if xc == "wb97x_v":
                r = h_map[nm]
                ratios.append(r["pint"]["becke"] / r["dnlc"])
                spans.append(r["span"])
            else:
                r = mf_map[(xc, nm)]
                assert abs(r["p_frz_over_dsup"] - r["pint"]["becke"] / r["dnlc"]) < 1e-6
                ratios.append(r["p_frz_over_dsup"])
                spans.append(r["span_family"])
        axA.bar(x + offs, ratios, width=w, color=col, edgecolor="none", label=lbl, zorder=2)
        axB.bar(x + offs, spans, width=w, color=col, edgecolor="none", label=lbl, zorder=2)

    axA.axhline(1.0, color="0.4", ls="--", lw=0.8, zorder=1)
    axA.set_ylim(0.75, 1.18)
    axA.set_ylabel(r"$P_{\mathrm{frz}}(\mathrm{Becke}) / \Delta E_{\mathrm{NLC}}$")
    st.panel(axA, "a", "Two-body saturation across VV10 functionals")
    st.tidy(axA)
    st.legend(axA, loc="upper left", ncol=3, fontsize=7.0)

    axB.set_ylim(0.0, 0.295)
    axB.set_ylabel("Becke-4 attribution span (kcal/mol)")
    axB.text(2, 0.015, "share=n/a\nacross all 3", ha="center", va="bottom",
             fontsize=6.5, color=st.SLATE)
    st.panel(axB, "b", "Attribution span ordering is functional-invariant")
    st.tidy(axB)
    axB.set_xticks(x)
    axB.set_xticklabels([s for _, s in order_names], fontsize=7.4)

    fig.tight_layout(h_pad=1.2)
    f = os.path.join(OUT, "fig_multifunc_comparison.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return f


def fig_large_and_twozone(wo5_data, sp_data):
    """WO5 Fig: (a) Two-zone cutoff convergence on 28-46 atom dimers; (b) def2-TZVP/level=2 vs 6-31G*/level=1 spans."""
    import numpy as np
    st.rc()

    large = wo5_data["large_systems_631gs_l1"]
    tzvp = {r["key"]: r for r in wo5_data["core_s22_def2tzvp_l2"]}
    sp_by_en = {s["name_en"].replace("···", "..."): s for s in sp_data["systems"]}

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.8, 3.25))

    # Panel (a): Two-zone asymptotic span vs cutoff R_c across 28-46 atom GMTKN55 dimers
    rc_vals = [3.5, 4.0, 4.5, 5.0, 5.5]
    rc_keys = [f"rc_{v:.1f}" for v in rc_vals]
    large_meta = {
        "S22_14_IndBz_stack": ("Ind···Bz (28, 3.9%)", st.BLUE, "-o"),
        "S22_07_AT_WC": ("A···T WC (30, 8.7%)", st.ORANGE, "-s"),
        "S22_15_AT_stack": ("A···T stack (30, 3.0%)", st.GREEN, "--^"),
        "ADIM6_AD5_pentane": ("$n$-C$_5$ dimer (34, 6.6%)", "#7b3294", "-.d"),
        "ADIM6_AD7_heptane": ("$n$-C$_7$ dimer (46, 7.9%)", "#b2182b", ":v"),
    }
    for r in large:
        lbl, col, fmt = large_meta[r["key"]]
        ys = [max(r["two_zone_all6"][k]["asymp_span"], 5e-5) for k in rc_keys]
        axA.plot(rc_vals, ys, fmt, color=col, lw=1.2, ms=4.0, mec="white", mew=0.4, label=lbl, zorder=3)

    axA.axhline(1e-3, color="0.45", ls="--", lw=0.8, zorder=1)
    axA.text(5.48, 1.18e-3, "0.001 kcal/mol", ha="right", va="bottom", fontsize=6.4, color="0.4")
    axA.set_yscale("log")
    axA.set_ylim(6e-5, 1.2e-2)
    axA.set_xlim(3.35, 5.65)
    axA.set_xticks(rc_vals)
    axA.set_xlabel(r"Two-zone cutoff $R_c$ (Å)")
    axA.set_ylabel(r"All-6 span of $E_{AB}^{\mathrm{asymp}}(R \geq R_c)$ (kcal/mol)")
    st.panel(axA, "a", "Two-zone tail invariance (28–46 atoms)")
    st.tidy(axA)
    st.legend(axA, loc="lower left", fontsize=6.0, title="Complex (atoms, ≥5 Å share)", title_fontsize=6.0)

    # Panel (b): def2-TZVP / level=2 vs 6-31G* / level=1 Becke-4 attribution spans across 8 S22 dimers
    order = [
        ("(H2O)2", "(H$_2$O)$_2$"),
        ("(NH3)2", "(NH$_3$)$_2$"),
        ("(CH4)2", "(CH$_4$)$_2$"),
        ("benzene dimer A", "Bz A"),
        ("benzene dimer B", "Bz B"),
        ("benzene...H2O", "Bz···H$_2$O"),
        ("benzene...NH3", "Bz···NH$_3$"),
        ("benzene...CH4", "Bz···CH$_4$"),
    ]
    x = np.arange(len(order))
    w = 0.36
    sp_631 = [sp_by_en[k]["span_family_kcal"] for k, _ in order]
    sp_tzv = [tzvp[k]["span_becke4_kcal"] for k, _ in order]

    axB.bar(x - w / 2, sp_631, width=w, color=st.BLUE, edgecolor="none", label="6-31G* / level 1", zorder=2)
    axB.bar(x + w / 2, sp_tzv, width=w, color=st.ORANGE, edgecolor="none", label="def2-TZVP / level 2", zorder=2)
    axB.set_ylim(0.0, 0.33)
    axB.set_xticks(x)
    axB.set_xticklabels([s for _, s in order], rotation=28, ha="right", fontsize=6.8)
    axB.set_ylabel("Becke-4 attribution span (kcal/mol)")
    st.panel(axB, "b", "Production basis & grid invariance")
    st.tidy(axB)
    st.legend(axB, loc="upper left", fontsize=6.6)

    fig.tight_layout(w_pad=1.6)
    f = os.path.join(OUT, "fig_large_and_twozone.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return f


def fig_kernel_params_and_scaling(wo6_data, sp_data):
    """WO6 Fig: (a) Distinct (b, C) kernel parameterizations; (b) C99+OpenMP strong scaling & speedup."""
    import numpy as np
    st.rc()

    sp_by_en = {s["name_en"].replace("···", "..."): s for s in sp_data["systems"]}
    kp_map = {(r["tag"], r["system"]): r for r in wo6_data["kernel_param_rows"]}

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.8, 3.3))

    # Panel (a): Becke-4 span across 4 distinct (b, C) parameter sets
    order = [
        ("(H2O)2", "(H$_2$O)$_2$"),
        ("(NH3)2", "(NH$_3$)$_2$"),
        ("(CH4)2", "(CH$_4$)$_2$"),
        ("benzene dimer A", "Bz A"),
        ("benzene dimer B", "Bz B"),
        ("benzene...H2O", "Bz···H$_2$O"),
        ("benzene...NH3", "Bz···NH$_3$"),
        ("benzene...CH4", "Bz···CH$_4$"),
    ]
    x = np.arange(len(order))
    w = 0.20
    series = [
        ("vv10", "VV10 (b=5.9)", st.BLUE),
        ("wb97x_v", r"$\omega$B97X-V (b=6.0)", st.ORANGE),
        ("lc_vv10", "LC-VV10 (b=6.3)", st.GREEN),
        ("r2scan_rvv10_b157", r"r$^2$SCAN+rVV10 (b=15.7)", "#7b3294"),
    ]
    for si, (tag, lbl, col) in enumerate(series):
        offs = (si - 1.5) * w
        vals = []
        for key, _ in order:
            if tag == "wb97x_v":
                vals.append(sp_by_en[key]["span_family_kcal"])
            else:
                vals.append(kp_map[(tag, key)]["span_becke4_kcal"])
        axA.bar(x + offs, vals, width=w, color=col, edgecolor="none", label=lbl, zorder=2)

    axA.set_ylim(0.0, 0.305)
    axA.set_xticks(x)
    axA.set_xticklabels([s for _, s in order], rotation=28, ha="right", fontsize=6.7)
    axA.set_ylabel("Becke-4 attribution span (kcal/mol)")
    st.panel(axA, "a", r"Kernel damping $b$ controls span")
    st.tidy(axA)
    st.legend(axA, loc="upper left", fontsize=5.9, ncol=1)

    # Panel (b): C99+OpenMP fused 6-scheme strong scaling (T=1..16)
    bench_meta = {
        "(H2O)2": ("(H$_2$O)$_2$ (6 at.)", st.BLUE, "-o"),
        "benzene dimer A": ("Bz dimer A (24 at.)", st.ORANGE, "-s"),
        "adenine...thymine (stack)": ("A···T stack (30 at.)", st.GREEN, "--^"),
        "n-heptane dimer (AD7)": ("$n$-C$_7$ dimer (46 at.)", "#b2182b", "-.d"),
    }
    for row in wo6_data["scaling_benchmark"]:
        lbl, col, fmt = bench_meta[row["system"]]
        thrs = sorted(v["threads"] for v in row["c_openmp"].values())
        t6 = [row["c_openmp"][f"T{t}"]["wall_c_6scheme_s"] for t in thrs]
        sp16 = row["c_openmp"][f"T{thrs[-1]}"]["speedup_6scheme_vs_6xnumpy"]
        axB.plot(thrs, t6, fmt, color=col, lw=1.25, ms=4.0, mec="white", mew=0.4, label=lbl, zorder=3)
        axB.annotate(f"{sp16:.0f}×", (thrs[-1], t6[-1]), xytext=(4, 0),
                     textcoords="offset points", ha="left", va="center", fontsize=6.4, color=col, fontweight="bold")

    # Ideal 1/T guide from n-heptane T=1
    ad7 = [r for r in wo6_data["scaling_benchmark"] if r["system"] == "n-heptane dimer (AD7)"][0]
    t_ref = np.array([1.0, 16.0])
    axB.plot(t_ref, ad7["c_openmp"]["T1"]["wall_c_6scheme_s"] / t_ref, ":", color="0.55", lw=0.85,
             label=r"ideal $1/T$ scaling", zorder=1)

    axB.set_xscale("log", base=2)
    axB.set_yscale("log")
    axB.set_xlim(0.85, 29.0)
    axB.set_xticks([1, 2, 4, 8, 16])
    axB.set_xticklabels(["1", "2", "4", "8", "16"])
    axB.set_xlabel("OpenMP threads $T$")
    axB.set_ylabel("Fused 6-scheme wall time (s)")
    st.panel(axB, "b", "C99+OpenMP scaling (vs 6×NumPy)")
    st.tidy(axB)
    st.legend(axB, loc="lower left", fontsize=5.8)

    fig.tight_layout(w_pad=1.6)
    f = os.path.join(OUT, "fig_kernel_params_and_scaling.png")
    fig.savefig(f, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return f


if __name__ == "__main__":
    if "--software-fig" in sys.argv:
        print("出图：", fig_sw_decomposition())
        sys.exit(0)
    h = load("step_h.json")
    if not h or not h["rows"]:
        sys.exit("没有 logs/step_h.json 侧车，先跑 step_h_s22.py")
    print("侧车：basis=%s level=%s 反泊松=%s 体系数=%d"
          % (h["basis"], h["level"], h["cpcorr"], len(h["rows"])))
    print("出图：", fig1(h["rows"]))
    print("出图：", fig2(h["rows"]))

    sp = load_cited("evidence/spatial_pair/spatial_pair_s22.json")
    if not sp or len(sp.get("systems", [])) != 8:
        sys.exit("缺少完整的 evidence/spatial_pair/spatial_pair_s22.json，拒绝出 WO3 实空间图")
    print("出图：", fig_spatial_distance_spectrum(sp))
    print("出图：", fig_atom_pair_heatmaps(sp))

    mf = load_cited("evidence/multifunc/multifunc_s22.json")
    if not mf or len(mf.get("rows", [])) != 16:
        sys.exit("缺少完整的 evidence/multifunc/multifunc_s22.json，拒绝出 WO3 多泛函图")
    print("出图：", fig_multifunc_comparison(mf, h["rows"]))

    wo5 = load_cited("evidence/large_and_basis/wo5_large_and_basis.json")
    if not wo5 or len(wo5.get("large_systems_631gs_l1", [])) != 5 or len(wo5.get("core_s22_def2tzvp_l2", [])) != 8:
        sys.exit("缺少完整的 evidence/large_and_basis/wo5_large_and_basis.json，拒绝出 WO5 图")
    print("出图：", fig_large_and_twozone(wo5, sp))

    wo6 = load_cited("evidence/kernel_params/wo6_kernel_params.json")
    if not wo6 or len(wo6.get("kernel_param_rows", [])) != 24 or len(wo6.get("scaling_benchmark", [])) != 4:
        sys.exit("缺少完整的 evidence/kernel_params/wo6_kernel_params.json，拒绝出 WO6 图")
    print("出图：", fig_kernel_params_and_scaling(wo6, sp))

    # 两个时间窗一起喂：正文报的是 33 对（两窗，无一更快），图少画一窗就是少报一个
    # 对本方不利的数。缺第二个窗时退回单窗并明说，不静默。
    w = []
    j = load_cited("evidence/scaling/step_j.json")
    if j and j["rows"]:
        w.append(("archived", j["rows"]))
    j2 = load_cited("evidence/scaling/step_j_rerun_20260930.json")
    if j2 and j2["rows"]:
        w.append(("rerun 2026-09-30", j2["rows"]))
    if not w:
        print("没有 step_j 侧车，跳过 fig3")
    else:
        if len(w) < 2:
            print("警告：只有一个时间窗，fig3 会与正文的 33 对/两窗口径不一致")
        print("出图：", fig3(w))
    # 图 4：结合能锚点的两条核对线。点位置从**被论文点名的 stdout** 现读，并与同一份
    # 文件自带的汇总表交叉比对（parse_ladder 里），任何一处不合就抛，不出图。
    ladders = [(b, parse_ladder(p)) for b, p in LADDER]
        # 反泊松列改读 2.12.1 的那份归档（理由写在 CP2121 上面）。侧车 step_h_l2cp.json 里是
    # 2.14.0 的数，它仍是跨版本对照的一端，但从今往后不当图的数据源。
    dft = parse_cp2121(2)
    print("  反泊松列 %s -> %s" % (CP2121, {SYS_EN[k]: v for k, v in dft.items()}))
    print("出图：", fig4(ladders, parse_xcheck(XCHECK), parse_nlc(NLCTAB), dft))
    pi_lad, pi_dft = parse_pi_ladder(), parse_pi_dft()
    print("出图：", fig5(pi_lad, pi_dft, ladders, dft))
    print("出图：", toc_graphic(pi_lad, pi_dft, ladders, dft))
