"""Convert the study inputs locally. Only analysis fields are retained."""
from pathlib import Path
import pandas as pd
import argparse
p = argparse.ArgumentParser()
p.add_argument('olink')
p.add_argument('demographics')
p.add_argument('--linked', help='Linked workbook with Participant_Master, for total HIV bands and HLA')
args = p.parse_args()
root = Path('raw_data')
root.mkdir(exist_ok=True)
if any((root / f).exists() for f in ('npx.csv', 'meta.csv')):
    raise FileExistsError("Prepared inputs exist. Use an empty raw_data directory to import new files.")
meta = pd.read_csv(args.demographics, dtype={'SampleID':str}).rename(
    columns={'Intact/10^6 PBMC  by FLIP':'Intact_10E6_FLIP'})
cols = ['SampleID','Cohort','Age','Gender','Intact_10E6_FLIP','CD4abs',
        'CD4CD8ratio','Days_since_HIV_diagnosis']
cols.extend(c for c in ["Race","CMV_status"] if c in meta)
if args.linked:
    t = pd.read_excel(args.linked, sheet_name='Participant_Master', dtype={'RawSampleID':str})
    t = t.set_index('RawSampleID',verify_integrity=True).loc[meta.SampleID]
    import numpy as np
    np.testing.assert_allclose(t['ECART_Intact/10^6 PBMC  by FLIP'],
                               meta.Intact_10E6_FLIP,atol=1e-8,equal_nan=True)
    meta['Total'] = t['ECART_Total HIV bands / 10^6 PBMC by FLIP'].to_numpy()
    for gene in ["A","A2","B","B2","CW","CW2"]:
        field = "ECART_HLAClass1" + gene
        if field in t:
            meta["HLA_"+gene] = t[field].to_numpy()
            cols.append("HLA_"+gene)
if 'Total' in meta:
    cols.append('Total')
y = pd.read_excel(args.olink,dtype={'SampleID':str},
                  usecols=['SampleID','Assay','OlinkID','UniProt','NPX'])
y = y[y.SampleID.isin(meta.SampleID)]
if (len(y) != 149 * 368 or len(meta) != 149 or not meta.SampleID.is_unique
        or meta.SampleID.isna().any() or y.Assay.nunique() != 368
        or y.duplicated(['SampleID','Assay']).any() or y[['Assay','NPX']].isna().any().any()):
    raise ValueError('Expected 149 participants with 368 distinct assays each. Check the sample mapping.')
for name,frame in [('meta',meta[cols]),('npx',y)]:
    frame.to_csv(root/(name+'.csv'),index=False,mode='x')

print("Prepared raw_data/meta.csv and raw_data/npx.csv")
