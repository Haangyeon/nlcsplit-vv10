"""Merge S22 all-22 shards, match to original spatial_pair systems by natm+e_tot, compare, six-scheme stats."""
import json, glob, statistics as st
new=[]
for f in sorted(glob.glob('evidence/spatial_pair_all22_cloud_s*/spatial_pair_s22.json')):
    for s in json.load(open(f))['systems']: s['_shard']=f.split('_s')[-1].split('/')[0]; new.append(s)
new.sort(key=lambda s:s['name'])
orig=json.load(open('evidence/spatial_pair/spatial_pair_s22.json'))['systems']
print(f"# systems in new set: {len(new)} ({', '.join(s['name'] for s in new)})")
print("\n## match to original evidence/spatial_pair (by natm and nearest e_tot_ha, accepted only if |dE|<1e-6 Ha)")
keys=['e_tot_ha','e_nl_ref_kcal','span_family_kcal','span_all6_kcal','l1_lt_4_5_pct_family','l1_lt_4_5_pct_all6']
for s in new:
    cands=[o for o in orig if o['natm']==s['natm'] and abs(o['e_tot_ha']-s['e_tot_ha'])<1e-6]
    for o in sorted(cands,key=lambda o:abs(o['e_tot_ha']-s['e_tot_ha']))[:1]:
        if True:
            dm=max(abs(o[k]-s[k]) for k in keys); wk=max(keys,key=lambda k:abs(o[k]-s[k]))
            bs=max(abs(a-b) for a,b in zip(o['bin_span_all6_kcal'],s['bin_span_all6_kcal']))
            print(f"{s['name']} <-> {o['name_en']}: dE_tot={s['e_tot_ha']-o['e_tot_ha']:+.2e} Ha; max|d(scalar keys)|={dm:.2e} ({wk}); max|d bin_span_all6|={bs:.2e}; span_all6 new={s['span_all6_kcal']:.6f} orig={o['span_all6_kcal']:.6f}")
print("\n## per-system table (new, all systems)")
print("system natm e_nl_ref  span_family span_all6  short/mid/long(all6)  L1<4.5%(all6)")
for s in new:
    b=s['band_spans_all6']
    print(f"{s['name']} {s['natm']:3d} {s['e_nl_ref_kcal']:8.3f} {s['span_family_kcal']:.4f} {s['span_all6_kcal']:.4f}  {b['short_lt_3_5_kcal']:.4f}/{b['mid_3_5_to_5_0_kcal']:.4f}/{b['long_ge_5_0_kcal']:.4f}  {s['l1_lt_4_5_pct_all6']:.2f}")
sp=[s['span_all6_kcal'] for s in new]; sf=[s['span_family_kcal'] for s in new]
rel=[s['span_all6_kcal']/abs(s['e_nl_ref_kcal'])*100 for s in new]
print(f"\nN={len(new)}: span_all6 min/median/max = {min(sp):.4f}/{st.median(sp):.4f}/{max(sp):.4f} kcal/mol; span_family {min(sf):.4f}/{st.median(sf):.4f}/{max(sf):.4f}")
print(f"span_all6/|E_NL| (%) min/median/max = {min(rel):.2f}/{st.median(rel):.2f}/{max(rel):.2f}")
lg=[s['band_spans_all6']['long_ge_5_0_kcal'] for s in new]
print(f"long(>=5 A) band span max = {max(lg):.5f} kcal/mol; N with long band >0.003: {sum(x>0.003 for x in lg)}")
