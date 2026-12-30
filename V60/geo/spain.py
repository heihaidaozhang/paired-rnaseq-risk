from summarise import *
import xml.etree.ElementTree as etree
from collections import Counter
def review():
 ids=sorted({pick(v['expxml'],r'<Biosample>SAMN([0-9]+)</Biosample>') for v in records('sra_[0-9]*.json') if 'PRJNA1291610' in v['expxml']})
 print('Records',len(ids),flush=True)
 if not ids:return
 out=cache/'spain.xml'
 if not out.exists():
    res=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params=dict(db='biosample',id=','.join(ids),retmode='xml'),timeout=35)
    res.raise_for_status()
    out.write_bytes(res.content)
 r=etree.fromstring(out.read_bytes())
 assert {v.attrib['accession']for v in r.findall('.//BioSample')}=={'SAMN'+i for i in ids}
 attrs=Counter(a.attrib.get('attribute_name') for a in r.findall('.//Attribute'))
 print(attrs)
 print([(d.attrib['attribute_name'],len(set(a.text for a in r.findall('.//Attribute')if a.attrib['attribute_name']==d.attrib['attribute_name']))) for d in r.findall('.//BioSample')[0].findall('.//Attribute')])
 print('titles',len(set(i.text for i in r.findall('.//Description/Title'))))
 print('all source fields',set(a.tag for a in r.iter()))
if __name__=='__main__':review()


