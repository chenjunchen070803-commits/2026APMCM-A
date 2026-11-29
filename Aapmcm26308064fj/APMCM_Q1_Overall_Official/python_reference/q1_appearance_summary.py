"""Summarize supplied RF counts; no fitting or land-cover truth construction."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'data' / 'development_rgb_strata_summary.csv'
ORDER = [('optical_dark', 'Dark'),
         ('optical_green_dominant', 'Green-dominant'),
         ('optical_other', 'Other'),
         ('optical_bright', 'Bright')]


def main():
    with SOURCE.open(encoding='utf-8-sig', newline='') as stream:
        rows = {row['appearance']: row for row in csv.DictReader(stream)
                if row['model'] == 'cooc'}
    output = []
    table = [r'\begin{table}[H]\centering\renewcommand{\baselinestretch}{1.05}\footnotesize\renewcommand{\arraystretch}{1.05}',
             r'\caption{Appearance-proxy errors of the selected RF. Areas are in km$^2$; these are not verified land-cover classes.}\label{tab:q1_proxy}',
             r'\begin{tabular}{@{}lrrrrr@{}}\toprule',
             r'RGB proxy & FPR (\%) & FNR (\%) & FP area & FN area & Net bias\\\midrule']
    for key, label in ORDER:
        row = rows[key]
        tp, fp, fn, tn = [int(row[k]) for k in ('TP', 'FP', 'FN', 'TN')]
        assert tp + fp + fn + tn == int(row['valid_pixels'])
        fpr, fnr = 100 * fp / max(1, fp + tn), 100 * fn / max(1, tp + fn)
        afp, afn = float(row['fp_km2']), float(row['fn_km2'])
        output.append(dict(appearance=key, pixels=int(row['valid_pixels']),
                           FPR_pct=fpr, FNR_pct=fnr, FP_km2=afp,
                           FN_km2=afn, net_bias_km2=afp-afn))
        table.append(f'{label} & {fpr:.2f} & {fnr:.2f} & {afp:.3f} & {afn:.3f} & {afp-afn:+.3f}' + r'\\')
    assert abs(sum(row['FP_km2'] for row in output) - 9.360841029096818) < 1e-10
    assert abs(sum(row['FN_km2'] for row in output) - 9.762306982150944) < 1e-10
    table += [r'\bottomrule\end{tabular}',
              r'\par\smallskip\raggedright For RGB samples scaled to $[0,1]$, let $b=(R+G+B)/3$ and $e=G-(R+B)/2$. Assign dark if $b<0.27$, then green-dominant if $e>0.025$, then bright if $b>0.55$, otherwise other. FPR$=FP/(FP+TN)$; FNR$=FN/(TP+FN)$.',
              r'\end{table}']
    (ROOT / 'sections' / 'appearance_table.tex').write_text('\n'.join(table)+'\n', encoding='utf-8')
    with (ROOT / 'figures' / 'matlab_output' / 'Q1_appearance_area_summary.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    print('PASS: four proxy groups partition the original FP/FN areas; no model changed.')


if __name__ == '__main__':
    main()
