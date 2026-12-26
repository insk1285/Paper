import struct,zlib,urllib.request,os,gzip,time
def _get(url,s,e):
    r=urllib.request.Request(url); r.add_header('Range',f'bytes={s}-{e}')
    for a in range(8):
        try:
            with urllib.request.urlopen(r,timeout=120) as f: return f.read()
        except Exception as ex: err=ex; time.sleep(0.5+a)
    raise err
def _blocks(raw):
    p=0; out=[]
    while p+18<=len(raw):
        xlen=struct.unpack('<H',raw[p+10:p+12])[0]; hd=12+xlen; bs=None
        q=p+12; ex=q+xlen
        while q<ex:
            si1,si2,sl=raw[q],raw[q+1],struct.unpack('<H',raw[q+2:q+4])[0]
            if si1==66 and si2==67: bs=struct.unpack('<H',raw[q+4:q+6])[0]+1
            q+=4+sl
        if bs is None or p+bs>len(raw): break
        out.append(zlib.decompress(raw[p+hd:p+bs-8],-15)); p+=bs
    return b''.join(out),p
class Tabix:
    def __init__(self,url,cache):
        self.url=url
        if not os.path.exists(cache) or os.path.getsize(cache)==0:
            open(cache,'wb').write(_get(url+'.tbi',0,10**8))
        d=gzip.decompress(open(cache,'rb').read()); assert d[:4]==b'TBI\x01'
        n_ref,fmt,cs,cb,ce,meta,skip,l_nm=struct.unpack('<8i',d[4:36])
        self.cols=(cs,cb,ce); names=d[36:36+l_nm].split(b'\x00'); o=36+l_nm; self.lin={}
        for i in range(n_ref):
            nb,=struct.unpack('<i',d[o:o+4]); o+=4
            for _ in range(nb):
                b,nc=struct.unpack('<Ii',d[o:o+8]); o+=8+16*nc
            ni,=struct.unpack('<i',d[o:o+4]); o+=4
            self.lin[names[i].decode()]=struct.unpack(f'<{ni}Q',d[o:o+8*ni]); o+=8*ni
    def rows(self,chrom,start,end,chunk=1<<16,cap=1<<23):
        iv=self.lin.get(chrom)
        if not iv: return
        i=min(max(0,start>>14),len(iv)-1); vo=iv[i]; pos=vo>>16; off=vo&0xffff
        carry=b''; got=0
        while got<cap:
            raw=_get(self.url,pos,pos+chunk-1)
            if not raw: return
            dec,used=_blocks(raw)
            if used==0: return
            if off: dec=dec[off:]; off=0
            parts=(carry+dec).split(b'\n'); carry=parts.pop()
            for ln in parts:
                if not ln or ln[0:1]==b'#': continue
                f=ln.split(b'\t',3)
                try: p=int(f[1])
                except (ValueError,IndexError): continue
                if p>end: return
                if p>=start: yield p,ln
            pos+=used; got+=used
