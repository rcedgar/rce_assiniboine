import sys, zipfile, re, xml.etree.ElementTree as ET
NS={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
    'r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
def col_idx(ref):
    s=re.match(r'[A-Z]+',ref).group(); n=0
    for ch in s: n=n*26+ord(ch)-64
    return n-1
def sheets(fn):
    z=zipfile.ZipFile(fn)
    ss=[]
    if 'xl/sharedStrings.xml' in z.namelist():
        for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si',NS):
            ss.append(''.join(t.text or '' for t in si.iter('{%s}t'%NS['m'])))
    wb=ET.fromstring(z.read('xl/workbook.xml'))
    rels=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
    rmap={r.get('Id'):r.get('Target') for r in rels}
    for s in wb.find('m:sheets',NS):
        tgt=rmap[s.get('{%s}id'%NS['r'])].lstrip('/')
        if not tgt.startswith('xl/'): tgt='xl/'+tgt
        rows=[]
        for row in ET.fromstring(z.read(tgt)).iter('{%s}row'%NS['m']):
            r={}
            for c in row.findall('m:c',NS):
                t=c.get('t'); v=c.find('m:v',NS)
                if t=='s': val=ss[int(v.text)]
                elif t=='inlineStr': val=''.join(x.text or '' for x in c.iter('{%s}t'%NS['m']))
                else: val=v.text if v is not None else None
                r[col_idx(c.get('r'))]=val
            rows.append([r.get(i) for i in range(max(r)+1)] if r else [])
        yield s.get('name'), rows
if __name__=='__main__':
    for fn in sys.argv[1:]:
        for name,rows in sheets(fn):
            cols={}
            for row in rows:
                for j,c in enumerate(row):
                    if isinstance(c,str) and len(c)>=50 and re.fullmatch(r'[ACGTUNRYKMSWBDHVacgtunrykmswbdhv\s]+',c):
                        cols[j]=cols.get(j,0)+1
            print(f"== {fn} [{name}] rows={len(rows)} seqcols={cols}")
            for row in rows[:3]: print('   ',[ (str(c)[:30] if c else c) for c in row[:12]])
