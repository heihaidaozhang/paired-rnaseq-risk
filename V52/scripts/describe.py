from pathlib import Path as P
import pandas as pd,re,sys
def read(e,path='metadata'):
 rows=[]
 for txt in (P(path)/('I'+str(e)+'.txt')).read_text(encoding='utf8',errors='replace').split('^SAMPLE = ')[1:]:
    d=dict(re.findall('!Sample_characteristics_ch1 = (.+?): (.*)',txt))
    d.update(gsm=txt.splitlines()[0],title=re.search('!Sample_title = (.*)',txt)[1],source=re.search('!Sample_source_name_ch1 = (.*)',txt)[1])
    rows.append(d)
 a=pd.DataFrame(rows)
 assert a.gsm.is_unique
 return a
def show(e):
 a=read(e)
 print(e,len(a),'|'.join(f'{k}:{a[k].nunique()}'+(' '+str(a[k].value_counts().to_dict())[:108] if 1<a[k].nunique()<10 else '') for k in a)[:550],a.title.iloc[0][:90],a.title.iloc[-1][:90])
if __name__=='__main__':
 for e in sys.argv[1:] or [p.stem[1:] for p in P('metadata').glob('I*.txt')]:show(e)
