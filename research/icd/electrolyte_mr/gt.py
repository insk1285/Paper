import struct,zlib,urllib.request,os,gzip,time
BASE="https://s3.amazonaws.com/1000genomes/release/20130502/supporting/GRCh38_positions/ALL.%s.phase3_shapeit2_mvncall_integrated_v3plus_nounphased.rsID.genotypes.GRCh38_dbSNP_no_SVs.vcf.gz"
def _get(url,s,e):
    r=urllib.request.Request(url); r.add_header('Range',f'bytes={s}-{e}')
    for a in range(6):
        try:
            with urllib.request.urlopen(r,timeout=90) as f: return f.read()
        except Exception as ex: err=ex; time.sleep(1+a)
    raise err
def bgzf_blocks(raw):
    p=0; out=[]
    while p+18<=len(raw):
        xlen=struct.unpack('<H',raw[p+10:p+12])[0]; hd=12+xlen; bsize=None
        q=p+12; endx=q+xlen
        while q<endx:
            si1,si2,slen=raw[q],raw[q+1],struct.unpack('<H',raw[q+2:q+4])[0]
            if si1==66 and si2==67: bsize=struct.unpack('<H',raw[q+4:q+6])[0]+1
            q+=4+slen
        if bsize is None or p+bsize>len(raw): break
        out.append(zlib.decompress(raw[p+hd:p+bsize-8],-15)); p+=bsize
    return b''.join(out),p
class Panel:
    def __init__(self,chrom,cache='/tmp/w/ld'):
        self.url=BASE%chrom; self.chrom=chrom.replace('chr','')
        p=os.path.join(cache,chrom+'.tbi')
        if not os.path.exists(p) or os.path.getsize(p)==0:
            open(p,'wb').write(_get(self.url+'.tbi',0,10**8))
        d=gzip.decompress(open(p,'rb').read()); assert d[:4]==b'TBI\x01',d[:4]
        n_ref,fmt,cs,cb,ce,meta,skip,l_nm=struct.unpack('<8i',d[4:36])
        names=d[36:36+l_nm].split(b'\x00'); o=36+l_nm; self.lin={}
        for i in range(n_ref):
            n_bin,=struct.unpack('<i',d[o:o+4]); o+=4
            for _ in range(n_bin):
                b,nc=struct.unpack('<Ii',d[o:o+8]); o+=8+16*nc
            n_intv,=struct.unpack('<i',d[o:o+4]); o+=4
            self.lin[names[i].decode()]=struct.unpack(f'<{n_intv}Q',d[o:o+8*n_intv]); o+=8*n_intv
    def lines(self,start,end,chunk=1<<20,maxbytes=1<<24):
        iv=self.lin[self.chrom]; i=min(max(0,start>>14),len(iv)-1)
        vo=iv[i]; pos=vo>>16; off=vo&0xffff; carry=b''; got=0
        while got<maxbytes:
            raw=_get(self.url,pos,pos+chunk-1)
            if not raw: return
            dec,used=bgzf_blocks(raw)
            if used==0: return
            if off: dec=dec[off:]; off=0
            parts=(carry+dec).split(b'\n'); carry=parts.pop()
            for ln in parts:
                if not ln or ln[0:1]==b'#': continue
                f=ln.split(b'\t',2)
                try: p=int(f[1])
                except (ValueError,IndexError): continue
                if p>end: return
                if p>=start: yield p,ln
            pos+=used; got+=used
