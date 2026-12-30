"""Metadata-only verification of the Spanish study. No expression values or patient linkage."""
from pathlib import Path
import csv,hashlib,io,json,zipfile,requests,xml.etree.ElementTree as E
base='https://pmc-oa-opendata.s3.amazonaws.com/PMC12427958.1/'
src={'s3xml':base+'PMC12427958.1.xml',
     'si_aws.zip':base+'ijms-26-08118-s001.zip',
     'si_cdn.zip':'https://mdpi-res.com/d_attachment/ijms/ijms-26-08118/article_deploy/ijms-26-08118-s001.zip',
     'bio':'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1291610&result=read_run&fields=run_accession,sample_accession,experiment_accession,experiment_title,sample_title&format=tsv'}
def get(url):
    r=requests.get(url,timeout=60)
    r.raise_for_status()
    return r.content
def report(data):
    sha=lambda b:hashlib.sha256(b).hexdigest()
    xml=E.fromstring(data['s3xml'])
    if not any('PRJNA1291610' in t for t in xml.itertext()):raise ValueError('Check article version')
    if data['si_aws.zip']!=data['si_cdn.zip']:raise ValueError('Review supplemental file changes')
    with zipfile.ZipFile(io.BytesIO(data['si_aws.zip'])) as z:files=z.namelist()
    records=list(csv.DictReader(io.StringIO(data['bio'].decode()),delimiter='\t'))
    return {'project':'PRJNA1291610','article_doi':'10.3390/ijms26178118',
            'counts_distinct':{k:len(set(r[k] for r in records)) for k in records[0]},
            'supplement_members':files,'supplement_sha256':sha(data['si_aws.zip']),
            'xml_sha256':sha(data['s3xml']),'run_list_sha256_sorted':sha(('\n'.join(sorted(r['run_accession'] for r in records))+'\n').encode())}
if __name__=='__main__':
    print(json.dumps(report({k:get(u) for k,u in src.items()}),indent=2))
