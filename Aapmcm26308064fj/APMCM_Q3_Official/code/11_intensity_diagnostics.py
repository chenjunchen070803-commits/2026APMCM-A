"""Apply frozen Q2 A+r categories transparently on the Q3 support scale."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/final'
M=json.loads((OUT/'metadata.json').read_text());P=ROOT.parent/'APMCM_Q2_Official/data/EXPERIMENT_PROTOCOL.json';protocol=json.loads(P.read_text());at=np.array(protocol['area_thresholds_km2']);rt=np.array(protocol['fraction_thresholds']);S=M['roi_area_km2'];local=pd.read_csv(ROOT/'results/change/area_scenarios.csv');central=local[local.scenario=='central'].iloc[0]
roman={1:'I',2:'II',3:'III',4:'IV'};rows=[]
transfer=pd.read_csv(ROOT/'results/q2_transfer/transfer_comparison.csv')
encoding_cases=[]
for variant,label in [('pre_linear_hh','Linear-HH consensus stress'),('pre_cdf_hv','CDF-HV consensus stress')]:
    match=transfer[(transfer.variant==variant)&(transfer.branch=='p_fused')]
    assert len(match)==1
    encoding_cases.append((label,float(match.iloc[0].local_new_core_supported_km2)))
for name,A in [('Strict consensus',M['consensus_lower_area_km2']),('Main consensus',M['primary_area_km2']),('Local central',M['local_area_km2']['central']),('Local upper',M['local_area_km2']['upper']),('Raw central new',central.new_total_before_buffer_km2)]+encoding_cases:
    r=A/S;ga=1+int(np.searchsorted(at,A,side='right'));gr=1+int(np.searchsorted(rt,r,side='right'));rows.append(dict(scenario=name,area_km2=A,support_km2=S,fraction=r,percent=100*r,area_category=roman[ga],proportion_category=roman[gr],joint_category=roman[max(ga,gr)],component_conflict=ga!=gr,interpretation='Frozen Q2 extent category on selected99.962km2 support; scale-specific screening, not depth or official severity'))
T=pd.DataFrame(rows);T.to_csv(OUT/'intensity_diagnostics.csv',index=False)
record=dict(support_km2=S,area_thresholds_km2=at.tolist(),fraction_thresholds=rt.tolist(),rule='max(1+sum(A>=area boundaries),1+sum(A/S>=fraction boundaries)); exact-boundary goes upward',threshold_source=str(P),threshold_source_sha256=hashlib.sha256(P.read_bytes()).hexdigest(),net_change_km2=float(central.net_change_km2),net_percent=float(100*central.net_change_km2/S),net_graded=False,scale_note='Q2 boundaries are training-tile quartiles. Applying unchanged area thresholds to a much larger AOI can conflict with relative-extent category. Joint category is an explicit screening output; target disaster severity is unverified.')
(OUT/'intensity_metadata.json').write_text(json.dumps(record,indent=2))
table='\\begin{tabular}{@{}lrrrrr@{}}\\toprule\nCandidate & $A$ (km$^2$) & $100A/S$ & $g_A$ & $g_r$ & Joint\\\\\\midrule\n'
for r in rows[:4]:table+=f"{r['scenario']} & {r['area_km2']:.4f} & {r['percent']:.4f}\\% & {r['area_category']} & {r['proportion_category']} & {r['joint_category']}\\\\\n"
table+='\\bottomrule\\end{tabular}\n';(ROOT/'sections/q3_intensity_table.tex').write_text(table)
print(T.to_string(index=False));print(json.dumps(record,indent=2))
