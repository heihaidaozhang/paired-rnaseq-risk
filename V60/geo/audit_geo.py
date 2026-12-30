"""Produce aggregate screening logs, excluding private sample labels."""
from summarise import *
from group144 import dec
from collections import Counter
prior=set('154200 177040 137143 193677 141221 116006 244679 283313 306437 137430 141571 65832 121212 197056 157194 268958 277961 330551 193309 151243 155176 311770 66511 67785 54456 63979 63980 77314 138485 144269 156451 249027 213761 147704 300278 287022 132195'.split())
reviews={
'330075':'Disease annotations without a verified participant and lesion status key in the earlier screen.',
'348321':'Osteoclast precursors or immune cell samples.',
'308055':'Overlapping biopsy titles with discovery GSE154200. Independent subset not verified.',
'328820':'Blood mononuclear cells.',
'331382':'Serial treated lesions. No matching baseline uninvolved panel identified.',
'279719':'CD14-positive monocytes.',
'302674':'Platelets.',
'290870':'Circulating T cells.',
'212836':'Lesional biopsies and separate normal controls. No confirmed matched baseline controls.',
'277596':'Synovial single-cell data.',
'272623':'Cell culture.',
'280414':'Nine nonlesional specimens in prior screen.',
'278330':'Single-cell immune study.',
'269981':'Single-cell study.',
'282511':'Isolated T cells.',
'268273':'Steatotic liver disease study without documented skin pairs.',
'254707':'Single-cell study.',
'237690':'Lupus fibroblasts.',
'235570':'Pityriasis rubra pilaris.',
'205501':'Checkpoint inhibitor arthritis study.',
'209981':'Pityriasis rubra pilaris.',
'186063':'13 psoriasis and 15 psoriatic arthritis patients. No verified public pairing key.',
'206391':'Spatial assay.',
'203415':'Ten psoriasis vulgaris patients.',
'194315':'Single-cell study.',
'178197':'Ten psoriasis participants with different specimen types.',
'171012':'Longitudinal treatment of 15 patients.',
'176509':'Single-cell experiment.',
'160310':'Diabetic retinopathy super-series.',
'160306':'Diabetic retinopathy.',
'146264':'Single-cell study.',
'150672':'Single-cell study.',
'138209':'BET inhibitor experiments. No documented baseline psoriasis panel.',
'121315':'Neutrophil extracellular trap exposure experiments.',
'114729':'Repeated post-treatment series without documented matched baseline panel.',
'117769':'Blood cells.',
'74697':'Separate healthy controls and treatment series.',
'47965':'Super-series, including perturbation study GSE47944.',
'47944':'Perturbation arms with repeated specimens from fewer than 24 labelled donor groups.',
'189266':'Hidradenitis suppurativa.',
'167074':'Sputum.',
'31037':'Small RNA sequencing.'}
sra={
'PRJNA1006804':('PAUSE. Controlled dbGaP reads with consent group GRU-IRB. No public count and pairing file established.','https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003395'),
'PRJNA1291610':('Spain, 34 reported baseline pairs with prior topical, biological or other therapy. Cannot verify treatment-naive status or map 70 SRA experiments to 68 biopsies and an integer count matrix.','https://doi.org/10.3390/ijms26178118'),
'PRJNA1286089':('23 people, longitudinal relapse study.','https://pubmed.ncbi.nlm.nih.gov/41319713/'),
'PRJNA686863':('20 PP, 20 PN and 20 NN labelled experiments. Fewer than 24 possible PP-PN pairs.','https://doi.org/10.1186/s13148-022-01250-6'),
'PRJEB28598':('ENA aliases identify E-MTAB-6556, repeated visits of ten patients.','https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6556')}
def run():
 project()
 dataset=json.loads((cache/'series.json').read_bytes())
 extra=list(records('more_*.json'))
 assert len(dataset)==247 and len(extra)==503
 assert len(set(i['accession'] for i in dataset+extra))==750
 assert sum(i['n_samples']>=48 for i in dataset)==49
 assert sum(i['n_samples']>=60 for i in dataset)==44
 with open(root/'geo_series.csv','w',encoding='utf8',newline='')as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['series','query','samples','previous_series_or_component','reason','source'])
    for r in sorted(dataset+extra,key=lambda s:s['accession']):
        n=r['n_samples']
        j=r['gse']
        primary=r in dataset
        msg='Earlier study or component. See V59 identifier audit and cohort notes.' if j in prior else ('Fewer than 48 records.' if n<48 else reviews.get(j))
        if msg is None:
            assert not primary,r['accession']
            if 'Expression profiling by high throughput sequencing' not in r['gdstype']:msg='Outside targeted assay category in broad query.'
            elif not re.search(r'psoria|secukinumab|ustekinumab|guselkumab|ixekizumab|brodalumab|risankizumab|tildrakizumab',r['summary']+' '+r['title'],re.I):msg='Supplemental design review. '+dec[j]+'. See review144.csv.'
            else:raise ValueError(r['accession'])
        w.writerow([r['accession'],'primary' if primary else 'supplemental',n,int(j in prior),msg,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+r['accession']])
 rows=list(csv.DictReader((cache/'projects.csv').open(encoding='utf8')))
 assert sum(int(q['n'])for q in rows)==19740 and len(rows)==171
 assert sum(int(q['n'])>=48 for q in rows)==35
 with open(root/'sra_projects.csv','w',encoding='utf8',newline='')as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['project','matched_experiments','GEO_crosswalk','assessment','source','other_evidence'])
    for r in rows:
        j=r['project']; g=r['geo']; n=int(r['n'])
        msg,ref=('Fewer than 48 matching experiments. Project may have other libraries.','') if n<48 else (('See GEO screening.','') if g else sra[j])
        w.writerow([j,n,g,msg,'https://www.ncbi.nlm.nih.gov/sra/?term='+j,ref])
 print('PASS',len(rows),'matched SRA projects,',len(dataset)+len(extra),'GEO studies.')
if __name__=='__main__':run()

