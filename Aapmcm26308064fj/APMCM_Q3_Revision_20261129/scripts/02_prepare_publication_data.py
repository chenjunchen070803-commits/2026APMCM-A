"""Collect verified numeric results for figures and the Q3 replacement section."""
from pathlib import Path
import json
import numpy as np,pandas as pd,rasterio as rio
from scipy.io import savemat
H=Path(__file__).resolve().parents[1];O=H/'publication_data'

def main():
    O.mkdir(exist_ok=True)
    E=pd.read_csv(H/'near_event/final_evidence_status.csv')
    indicators=['S1_20260627_gmm_low_p90_all','L8_Jul01_QA','S2_Jul03_C1_XML',
        'S1_20260704_gmm_low_p90_all','s2_jul08','landsat_jul09','s2_jul10','S2_Jul12_C1_XML','S2_Jul13_C1_XML']
    labels=['Jun 27 S1 (-10d)','Jul 1 L8 (-6d)','Jul 3 S2 (-4d)','Jul 4 S1 (-3d)',
        'Jul 8 S2 (+1d)','Jul 9 L9 (+2d)','Jul 10 S2 (+3d)','Jul 12 S2 (+5d)','Jul 13 S2 (+6d)']
    rows=[]
    for key,label in zip(indicators,labels):
        z=E[E.indicator==key];assert len(z)==1,(key,E.indicator.tolist());r=z.iloc[0].to_dict()
        r['label']=label;r['core_visible_percent']=100*r['core_visible_km2']/1.222
        r['water_agreement_available']=r['core_visible_km2']>0
        rows.append(r)
    T=pd.DataFrame(rows);T.to_csv(O/'dated_support_selected.csv',index=False)
    A=pd.read_csv(H/'model_study/encoding_branch_ablation.csv');A=A[A.k==3]
    specs=[('pre_cdf_hh','p_rf','RF22 (CDF-HH)'),('pre_cdf_hh','p_nn','Area U-Net (CDF-HH)'),
        ('pre_cdf_hh','p_fused','Fusion (CDF-HH)'),('pre_cdf_hv','p_fused','Fusion (CDF-HV)'),('pre_linear_hh','p_fused','Fusion (Linear-HH)')]
    r=[]
    for e,b,l in specs:
        z=A[(A.encoding==e)&(A.branch==b)].iloc[0].to_dict();z['label']=l;r.append(z)
    B=pd.DataFrame(r);B.to_csv(O/'branch_comparison_selected.csv',index=False)
    M=dict(np.load(H/'baseline/canonical_masks.npz'))
    with rio.open(H/'near_event/S1_20260704_gmm_low_p90_all_water.tif') as s:pre_sar=s.read(1)>0;profile=s.profile.copy()
    prior_flag=M['core']&pre_sar;screened=M['core']&~pre_sar
    # This is delivered as an unadopted reference scenario, never overwriting core.
    p=profile.copy();p.update(dtype='uint8',nodata=None)
    for name,a in [('pre_sar_waterlike_overlap',prior_flag),('pre_sar_screened_core_UNADOPTED',screened)]:
        with rio.open(O/(name+'.tif'),'w',**p) as s:s.write(a.astype('uint8'),1)
    D=dict(np.load(H/'baseline/original/results/change/change_arrays.npz'))
    yy,xx=np.where(prior_flag)
    pd.DataFrame(dict(row=yy,col=xx,x_m=D['x'][prior_flag],y_m=D['y'][prior_flag],lulc_code=D['lulc'][prior_flag])).to_csv(O/'pre_sar_overlap_locations.csv',index=False)
    savemat(O/'comparison_plot_data.mat',dict(visible_percent=T.core_visible_percent.to_numpy(),water_km2=T.core_water_support_km2.to_numpy(),available=T.water_agreement_available.to_numpy(),labels=np.array(labels,dtype=object),branch_area=B.core_km2.to_numpy(),branch_labels=np.array(B.label.tolist(),dtype=object)),do_compression=True)
    before=json.loads((H/'baseline/BASELINE.json').read_text(encoding='utf8'))['area_km2']
    net=float((M['post'].sum()-M['pre'].sum())*.0004)
    ledger_values=dict(before,net_change=net)
    comparison=pd.DataFrame([dict(quantity=k,before_km2=v,after_reference_km2=v,common_support_km2=before['common'],percent_of_common_support=100*v/before['common'],status='unchanged actual reference masks') for k,v in ledger_values.items()])
    comparison.to_csv(O/'before_after_reference.csv',index=False)
    result=dict(reference_core_km2=float(M['core'].sum()*.0004),near_pre_waterlike_overlap_km2=float(prior_flag.sum()*.0004),
        unadopted_screened_scenario_km2=float(screened.sum()*.0004),reference_masks_changed=False,
        scenario_semantics='Only removes the fixed July4 exploratory low-return indicator; no claim that those cells are verified permanent water. Not adopted into the Q4/Q5 interface.')
    (O/'REFERENCE_SCENARIO_STATUS.json').write_text(json.dumps(result,indent=2),encoding='utf8');print(json.dumps(result,indent=2))

if __name__=='__main__':main()
