"""Curated design groups for the 144 supplemental records. Rerun after design.py."""
from summarise import *
groups={
'Systemic sclerosis or lung fibrosis':'100250 104174 130955 195452 217067 231692 231694 99999',
'Other inherited or chronic dermatologic disease':'108849 154773 186075 192832 218012 239914 280583 285008 298908 299256 315442',
'Atopic dermatitis':'184509 199046 232127 256050 328048',
'Infection or infectious challenge':'137108 137110 162760 169440 174198 214397 242171 242252 255918 329527',
'Other inflammatory disease or non-target immune cells':'168492 169149 192461 226896 242232 275871 290450 290554 308745 316149 322641 326184 331003 334588',
'Normal tissue, ageing, exposure or injury':'120795 137897 165816 218810 246179 263846 264314 282562 345750 354815',
'Oncology, neoplasia or precancer':'110590 112509 113113 113890 120511 120597 122369 122372 140432 141828 142441 142443 158403 158506 161019 161853 164641 164694 166048 167473 169725 174252 180943 181525 184398 188469 188470 193103 209998 211906 212375 220998 221000 221001 221150 224941 224942 227690 233120 233121 235090 235091 235092 235093 243572 244984 256466 256467 281260 281492 283522 284075 284467 28866 292992 303456 312368 342591 78519 79968 81383 89127 89129 98394',
'Technical method, cell model or molecular perturbation':'100855 128790 128796 199324 202899 232303 255325 255326 271965 278549 288482 294051 325569 342214 47792 51783 63055 63058 85089 85353 85356 86464'}
dec={i:k for k,v in groups.items() for i in v.split()}
def review():
 rows=list(records('more_*.json'))
 chosen=[i for i in rows if i['gse'] in dec]
 print(len(chosen),len(dec))
 assert len(chosen)==len(dec)==144
 with open(root/'review144.csv','w',encoding='utf8',newline='')as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['series','design_group','summary_type','overall_design_retrieved','psoria_mention_in_title_summary_design_or_sample_titles','source'])
    for s in sorted(chosen,key=lambda i:i['accession']):
        j=s['accession']
        p=cache/(j+'.soft')
        t=p.read_text(encoding='utf8',errors='replace') if p.exists() else ''
        design=' '.join(v for v in t.splitlines() if v.startswith('!Series_overall_design'))
        full=s['title']+' '+s['summary']+' '+design+' '+' '.join(k['title'] for k in s['samples'])
        hit=int(bool(re.search('psoria',full,re.I)))
        if hit or not design:print(j,hit,design[:145])
        w.writerow([j,dec[s['gse']],'super-series pointer' if 'This SuperSeries is composed' in s['summary'] else 'series summary',int(bool(design)),hit,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+j])
if __name__=='__main__':review()
