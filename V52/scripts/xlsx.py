"""Read the deposited workbook without modifying it. Python plus openpyxl."""
import openpyxl,csv
from pathlib import Path as P
a=openpyxl.load_workbook('raw/GSE283313_Rawcounts.xlsx',read_only=True,data_only=True)
it=a['Sheet1'].values
h=next(it)
assert h[:2]==('GeneID','Length') and len(set(h[2:]))==len(h[2:])==87
with open('work/xlsx283313.tsv','w',encoding='utf8',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow([h[0],*h[2:]])
 for i,row in enumerate(it):
    assert row[0] and all(isinstance(x,(int,float)) and int(x)==x and 0<=x<2**31 for x in row[2:]),i
    w.writerow([row[0],*map(int,row[2:])])
assert i+1==62750
print('PASS XLSX',i+1,len(h)-2)
