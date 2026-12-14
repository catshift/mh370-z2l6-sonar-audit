"""Check Mandarin and English renderings as well as a second, longer archive capture."""
from archive_reports import *
SAMPLES=[
    ('zh2',110,'20180221204327','www.mh370.gov.my:80','mandarin-version','Y7PSTNX6622HAHCBPCNT7ZSKEY5BUZCK'),
    ('zh11',135,'20210411175412','www.mh370.gov.my','10-april-2018-mandarin-version','KYK73FGB5DFCMYXEPFSU3IAQJWTCR6HQ'),
    ('zh12',137,'20210411195006','www.mh370.gov.my','17-april-mandarin-version','LJMAQQTRIGA2JLBVTAXRKORUDQBUYOH6'),
    ('full12',136,'20220618170404','mh370.gov.my','17-april-english-version','LPJUFPI6XTD7IPBYPYMDMMQ6BLRHFNRO'),
    ('complete12',137,'20220618170355','mh370.gov.my','17-april-mandarin-version','ARE6UZKCTBABF6E2EBAETCBQA555XNVH')]
def check():
    out=[];checks=[]
    for n,k,t,host,name,sha in SAMPLES:
        url=f'https://web.archive.org/web/{t}id_/http://{host}/en/mh370-underwater-search-2018?download={k}:{name}'
        out.append(get(dict(n=n,id=k,url=url,sha1_b32=sha)))
    src=pd.DataFrame(out)
    fname=ROOT/'other_sources.csv'
    if fname.exists():assert pd.read_csv(fname).equals(src)
    else:src.to_csv(fname,index=False)
    def images(doc):
        return {hashlib.sha256(doc.extract_image(x[0])['image']).hexdigest():x[0]for p in doc for x in p.get_images()}
    for row in out:
        v=row['n'];i=2 if v=='zh2' else 11 if v=='zh11' else 12
        file=(CACHE/f'u{v}.pdf')
        orig=CACHE/f'u{i}.pdf'
        g=pymupdf.open(orig);f=pymupdf.open(file)
        q=images(g)
        z=images(f)
        related=sorted([q[k] for k in z if k in q])
        if i==2:
            for d in [f,g]:
                s=d[1].get_text()
                assert '608.2066.66' in s and '6093679.66' in s
        if v=='full12':assert not f.is_repaired and all(j in related for j in [33,38,41])
        if v=='complete12':assert not f.is_repaired
        checks.append(dict(name=v,n=i,bytes=file.stat().st_size,original_bytes=orig.stat().st_size,
                 full_prefix=file.read_bytes().startswith(orig.read_bytes()),repaired=f.is_repaired,first_repaired=g.is_repaired,
                 pages=len(f),images=len(z),same=len(related),xref=' '.join(map(str,related))))
        g.close();f.close()
    a=pd.DataFrame(checks)
    a.to_csv(ROOT/'edition_checks.csv',index=False)
    print(a.to_string(index=False))
if __name__=='__main__':check()
