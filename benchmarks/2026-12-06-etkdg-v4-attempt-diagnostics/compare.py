"""Summarize the paired all-in-one interpolation experiment."""
import json, statistics, sys
from pathlib import Path
a,b=(json.loads(Path(p).read_text()) for p in sys.argv[1:3])
x={r['index']:r for r in a['rows']};y={r['index']:r for r in b['rows']}
common=[i for i in x if 'aligned_rmsd_A' in x[i] and 'aligned_rmsd_A' in y[i]]
delta=[y[i]['aligned_rmsd_A']-x[i]['aligned_rmsd_A'] for i in common]
res={'unfused':a['summary'],'fused':b['summary'],'paired':len(common),
     'aligned_improved_over_1e-6_A':sum(z < -1e-6 for z in delta),
     'aligned_worsened_over_1e-6_A':sum(z > 1e-6 for z in delta),
     'aligned_within_1e-6_A':sum(abs(z)<=1e-6 for z in delta),
     'aligned_median_delta_A':statistics.median(delta),
     'raw_0_01_gained':sum(y[i]['max_raw_component_A']<.01<=x[i]['max_raw_component_A'] for i in common),
     'raw_0_01_lost':sum(x[i]['max_raw_component_A']<.01<=y[i]['max_raw_component_A'] for i in common),
     'success_changed':[{'index':i,'unfused':x[i]['chematic_ok'],'fused':y[i]['chematic_ok']} for i in x if x[i]['chematic_ok']!=y[i]['chematic_ok']]}
Path(sys.argv[3]).write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
