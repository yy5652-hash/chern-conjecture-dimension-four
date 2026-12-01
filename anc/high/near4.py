"""Desingularized rectangle covers for the balanced S=12 candidate."""
import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from flint import fmpz_mat
import check_exact as C
import cartan4 as P
import balanced4
import radius4 as R
from endpoint4 import Quad, echelon
from cartan4 import rat
from far4 import R as WIDTH, WQ, product

DT,DU=10,14
BITS,GUARD=40,32


def frame_map():
    out=[[] for _ in C.factor]
    _,jets=P.kernel_rows()
    for b,B in enumerate(C.blocks):
        n=len(B)
        zz=[jet[b] for jet in jets if any(jet[b])]
        _,pivot,ids=echelon(zz,n)
        vectors=[[(i,P.ONE)] for i in range(n) if i not in pivot]
        m=len(vectors)
        vectors.extend([[(i,q) for i,q in enumerate(zz[k]) if q] for k in ids])
        for j,v in enumerate(vectors):
            for i,u in enumerate(vectors[:j+1]):
                dst=int(C.offsets[b])+j*(j+1)//2+i
                weights={}
                for a,x in u:
                    for c,y in v:
                        idx=int(C.offsets[b])+max(a,c)*(max(a,c)+1)//2+min(a,c)
                        weights[idx]=weights.get(idx,P.ZERO)+x*y
                for idx,q in weights.items():
                    if q:out[idx].append((dst,int(i>=m)+int(j>=m),R.qpoly(q)))
    return out


def project(fields):
    mapping=frame_map()
    out=[]
    for col in fields:
        dd={}
        for src,p in enumerate(col):
            if p:
                for dst,k,q in mapping[src]:
                    dd[dst,k]=dd.get((dst,k),R.zero)+p*q
        out.append({key:v%R.modulus for key,v in dd.items() if v%R.modulus})
    return out


def sectors(which,band):
    t,u=R.h,R.z
    lo,hi=band
    d=C.fq(WIDTH)*(R.unit*C.fq(lo)+C.fq(hi-lo)*t)
    fixed=R.unit*C.fq(WIDTH*lo)
    if which==0:return d,d*u,fixed
    if which==1:return -d,d*u,fixed
    return d*(2*u-1),d,fixed


def svec_scale():
    return np.array([1 if i==j else 2**.5 for B in C.blocks for j in range(len(B)) for i in range(j+1)])


def raw(projected,which,band):
    h,z,d=sectors(which,band)
    pcols=[]
    for j,col in enumerate(projected):
        table={}
        for (dst,k),p in col.items():
            a=p.compose(h,z,R.r)
            if j:a*=d**(2-k)
            elif k:a=R.divide(a,d**k)
            if a:table[dst]=a
        pcols.append(table)
    # The entire tile uses one constant invertible congruence. In particular
    # the transformed Gram kernels remain constant at every Bernstein control.
    _,jets=P.kernel_rows()
    packed=lambda off,i,j:int(off)+max(i,j)*(max(i,j)+1)//2+min(i,j)
    for b,B in enumerate(C.blocks):
        _,piv,_=echelon([s[b] for s in jets if any(s[b])],len(B))
        k=len(piv);m=len(B)-k;off=C.offsets[b]
        if not k:continue
        def value(i,j):
            p=pcols[0].get(packed(off,i,j),R.zero)
            return float(sum(P.fq(v)*R.root**int(n)/2**int(u) for (t,u,n),v in p.to_dict().items() if not t))
        a=np.array([[value(i,j) for j in range(m)] for i in range(m)])
        q=np.array([[value(i,m+j) for j in range(k)] for i in range(m)])
        shear=np.clip(np.linalg.lstsq(a,q,rcond=1e-6)[0],-200,200)
        dy=lambda x:C.fq(F(round(float(x)*2**32),2**32))
        w=[[R.ctx.constant(dy(shear[i,a]))
            for a in range(k)] for i in range(m)]
        for col in pcols:
            g=lambda i,j:col.get(packed(off,i,j),R.zero)
            old=[[g(i,m+j) for j in range(k)] for i in range(m)]
            aw=[[sum((g(i,j)*w[j][a] for j in range(m) if g(i,j)),R.zero)
                 for a in range(k)] for i in range(m)]
            for a in range(k):
                for c in range(a+1):
                    col[packed(off,m+a,m+c)]=g(m+a,m+c)+sum((w[i][a]*(aw[i][c]-old[i][c])
                                                             -old[i][a]*w[i][c] for i in range(m)),R.zero)
            for i in range(m):
                for a in range(k):col[packed(off,i,m+a)]=old[i][a]-aw[i][a]
    out=[]
    for col in pcols:
        table={}
        for dst,a in col.items():
            if a:
                dic={}
                for ex,v in a.to_dict().items():
                    i,l,m=map(int,ex)
                    assert m in (0,1)
                    dic.setdefault((i,l),[F(0),F(0)])[m]=P.fq(v)
                table[dst]=dic
        out.append(table)
    # Constant diagonal congruence in the (U,Z/d) frame.
    ds=[]
    for b,B in enumerate(C.blocks):
        powers=[]
        for i in range(len(B)):
            ix=C.offsets[b]+i*(i+1)//2+i
            v=sum((a+b_*R.root)*F(1,2)**q for (p,q),(a,b_) in out[0][ix].items() if p==0)
            powers.append(min(10,max(-10,round(-math.log2(max(1e-10,abs(float(v))))/2))))
        ds.extend(powers[i]+powers[j] for j in range(len(B)) for i in range(j+1))
    return out,ds


def basis_transform():
    ex=[(i,j) for i in range(DT+1) for j in range(DU+1)]
    den=math.lcm(*(math.comb(DT,p)*math.comb(DU,q) for p,q in ex))
    transform=fmpz_mat([[math.comb(i,p)*math.comb(j,q)*(den//(math.comb(DT,p)*math.comb(DU,q)))
                          if i>=p and j>=q else 0 for i,j in ex] for p,q in ex])
    return ex,den,transform


def root_net(projected,which,band):
    cols,ds=raw(projected,which,band)
    ex,den,transform=basis_transform();pi={v:i for i,v in enumerate(ex)}
    total=sum(map(len,cols));net=np.empty((len(ex),total),dtype=np.int64)
    parts=[];batch=[];start=offset=0;err=1
    def flush():
        nonlocal start
        if not batch:return
        matrix=fmpz_mat(batch)*transform
        dv=den<<GUARD
        for i in range(len(batch)):
            for j in range(len(ex)):
                val=(2*int(matrix[i,j])+dv)//(2*dv)
                assert abs(val)<2**56
                net[j,start+i]=val
        start+=len(batch);batch.clear()
    for field,col in enumerate(cols):
        terms=[]
        for dst,p in col.items():
            if field>=11:assert set(p)<={(0,0)},'nonconstant transformed Gram kernel'
            scale=F(2)**ds[dst]
            coeffs={}
            for ij,(a,b) in p.items():
                coeffs[ij]=((a+b*R.root)*scale,abs(b)*scale/(1<<R.sqrtbits))
            terms.append((dst,coeffs))
        sup=max((sum(abs(v)+d for v,d in p.values()) for _,p in terms),default=F(0))
        # Field scalings are arbitrary positive constants for the free multipliers.
        magnitude_shift=sup.denominator.bit_length()-sup.numerator.bit_length() if sup else 0
        shift=max(-80,min(80,magnitude_shift)) if field else min(0,12+magnitude_shift)
        field_scale=F(2)**shift
        dest=[]
        for dst,p in terms:
            dest.append(dst);arr=[0]*len(ex);tail=F(0)
            for ij,(v,rad) in p.items():
                if ij not in pi:
                    tail+=(abs(v)+rad)*field_scale
                else:
                    v*=field_scale*(1<<(BITS+GUARD));n=v.numerator//v.denominator
                    arr[pi[ij]]=n
                    tail+=rad*field_scale+F(1,1<<(BITS+GUARD))
            err=max(err,1+math.ceil(tail*(1<<BITS)))
            batch.append(arr);offset+=1
            if len(batch)==48:flush()
        parts.append((slice(offset-len(dest),offset),np.array(dest,dtype=int)))
    flush()
    print('sector controls',which,band,total,'fields',len(cols),'root error',err,flush=True)
    return net.reshape(DT+1,DU+1,total),parts,err


def witness(val,parts):
    import scipy.sparse as sp
    import clarabel
    sv=svec_scale()
    table=np.zeros((len(parts),len(sv)))
    for j,(sl,m) in enumerate(parts):
        table[j,m]=val[sl]/2.**BITS
    idx=np.array([i==j for B in C.blocks for j in range(len(B)) for i in range(j+1)])
    z=np.zeros(len(parts)-1,np.int64)
    test=lambda v:min(np.linalg.eigvalsh(C.unpack(v[None,:],b)[0])[0] for b in range(8))
    initial=test(table[0])
    if initial>3e-4:return z
    A=sp.csc_matrix(-(table[1:]*sv).T)
    n=A.shape[1]
    st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
    st.tol_gap_abs=st.tol_feas=1e-10
    cones=[clarabel.PSDTriangleConeT(len(B)) for B in C.blocks]
    best=(initial,z)
    for target in (2e-4,2e-6,1e-8):
        rhs=table[0]*sv-idx*target
        sol=clarabel.DefaultSolver(sp.eye(n,format='csc'),np.zeros(n),A,rhs,cones,st).solve()
        x=np.asarray(sol.x)
        if np.isfinite(x).all() and max(abs(x))<2**16:
            w=np.rint(x*WQ).astype(np.int64)
            t=test(table[0]+w.astype(float)@table[1:]/WQ)
            if t>best[0]:best=t,w
            if t>=.75*target:return best[1]
    if best[0]>0:return best[1]
    raise ArithmeticError(f'no positive vertex proposal, best {best[0]}')


def split(net,axis):
    a=net.swapaxes(0,axis)
    left=a.copy();right=a.copy();cur=a
    n=len(a)-1
    for i in range(1,n+1):
        cur=C.midpoint(cur[:-1],cur[1:])
        left[i]=cur[0];right[n-i]=cur[-1]
    return left.swapaxes(0,axis),right.swapaxes(0,axis)


def sources():
    res=[];dv=(DT+1)*(DU+1)
    for a,b in ((0,0),(0,1),(1,0),(1,1)):
        oo=[];ii=[];wt=[]
        for i in range(DT+2):
            for j in range(DU+2):
                w=(i if a else DT+1-i)*(j if b else DU+1-j)
                if w:oo.append(i*(DU+2)+j);ii.append((i-a)*(DU+1)+j-b);wt.append(w)
        res.append(tuple(map(np.array,(oo,ii,wt))))
    return dv,res


DV,SOURCES=sources()


def matrices(net,parts,ws,err):
    n=net.reshape(-1,net.shape[-1]);nmat=len(C.factor)
    acc=np.zeros(((DT+2)*(DU+2),nmat),np.int64)
    bound=0
    maxima=[C.magnitude(n[:,sl]) if len(mi) else 0 for sl,mi in parts]
    for src,w in zip(SOURCES,ws,strict=True):
        assert max(abs(int(v)) for v in w)<2**49
        limit=maxima[0]+sum((f*abs(int(x))+WQ-1)//WQ for f,x in zip(maxima[1:],w))
        assert limit+len(w)<C.INTMAX//8
        mat=np.zeros((len(n),nmat),np.int64)
        sl,mi=parts[0];mat[:,mi]=n[:,sl]
        scale=np.full(nmat,WQ,dtype=np.int64);floors=np.zeros(nmat,dtype=np.int64)
        for (sl,mi),x in zip(parts[1:],w):
            if x and len(mi):
                mat[:,mi]+=product(n[:,sl],x)
                scale[mi]+=abs(x);floors[mi]+=1
        oo,ii,wt=src;a=mat[ii]
        acc[oo]+=(a//DV)*wt[:,None]+((a%DV)*wt[:,None]//DV)
        bound=max(bound,(err*int(scale.max())+WQ-1)//WQ+int(floors.max()))
    return acc,bound+4


class GramControls:
    def __init__(self,root,parts,err):
        self.err=err
        self.cols=[]
        for sl,mi in parts[11:]:
            vals=root[0,0,sl]
            assert np.all(root[:,:,sl]==vals)
            self.cols.append((mi,vals))
        table=np.zeros((len(self.cols),len(C.factor)))
        for j,(mi,vals) in enumerate(self.cols):table[j,mi]=vals/2.**BITS
        self.table=table

    def adjust(self,w):
        shifts=np.zeros(len(C.factor),np.int64)
        scales=np.zeros_like(shifts);floors=np.zeros_like(shifts)
        total=0
        for j,x in w:
            mi,v=self.cols[j]
            if not len(mi):continue
            total+=(C.magnitude(v)*abs(x)+WQ-1)//WQ if len(v) else 0
            if total>=C.INTMAX//16:raise OverflowError('Gram proposal too large')
            shifts[mi]+=product(v,x);scales[mi]+=abs(x);floors[mi]+=1
        return shifts,(self.err*int(scales.max())+WQ-1)//WQ+int(floors.max())

    def score(self,M,err):
        least=np.full(len(M),np.inf)
        for b,B in enumerate(C.blocks):
            m=C.unpack(M,b).astype(float)
            least=np.minimum(least,np.linalg.eigvalsh(m)[:,0]-len(B)*err)
        return least

    def proposal(self,mat,target):
        import clarabel
        import scipy.sparse as sp
        sv=svec_scale()
        ix=np.array([i==j for B in C.blocks for j in range(len(B)) for i in range(j+1)])
        rhs=mat*sv/2.**BITS-target*ix
        n=len(self.cols)
        st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
        st.tol_gap_abs=st.tol_feas=1e-11
        sol=clarabel.DefaultSolver(sp.eye(n,format='csc'),np.zeros(n),sp.csc_matrix(-(self.table*sv).T),rhs,
                                  [clarabel.PSDTriangleConeT(len(B)) for B in C.blocks],st).solve()
        x=np.array(sol.x)
        if not np.isfinite(x).all() or max(abs(x))>=2**16:return []
        return [(j,int(v)) for j,v in enumerate(np.rint(x*WQ)) if v]

    def design(self,mat,b):
        scores=self.score(mat,b)
        left=np.flatnonzero(scores<=1)
        keep=np.flatnonzero(scores>1)
        if len(keep) and not C.positive(mat[keep],b):return None
        groups=[]
        for _ in range(12):
            if not len(left):return {'g':groups}
            worst=left[np.argmin(scores[left])]
            selected=False
            for target in (max(1e-5,100*b/2.**BITS),max(1e-8,40*b/2.**BITS)):
                w=self.proposal(mat[worst].astype(float),target)
                if not w:continue
                try:delta,extra=self.adjust(w)
                except OverflowError:continue
                if C.magnitude(mat)+C.magnitude(delta)>=C.INTMAX//2:continue
                moved=mat[left]+delta
                good=self.score(moved,b+extra)>1
                if not good[left==worst].all() or not C.positive(moved[good],b+extra):continue
                groups.append([left[good].tolist(),[[j,rat(F(x,WQ))] for j,x in w]])
                left=left[~good];selected=True;break
            if not selected:break
        return {'g':groups} if not len(left) else None

    def replay(self,node,mat,b):
        assert set(node)=={'g'}
        used=set()
        for ids,items in node['g']:
            assert ids and len(set(ids))==len(ids) and not used.intersection(ids)
            assert all(type(i) is int and 0<=i<len(mat) for i in ids)
            w=[]
            for j,v in items:
                x=C.rational(v)*WQ
                assert type(j) is int and 0<=j<len(self.cols) and x.denominator==1 and abs(x)<2**49
                w.append((j,int(x)))
            assert len(set(j for j,_ in w))==len(w)
            delta,extra=self.adjust(w)
            assert C.magnitude(mat)+C.magnitude(delta)<C.INTMAX//2
            assert C.positive(mat[ids]+delta,b+extra)
            used.update(ids)
        left=sorted(set(range(len(mat)))-used)
        assert not left or C.positive(mat[left],b)


def run_sector(which,projected,data,design,band):
    root,parts,err=root_net(projected,which,band)
    gram=GramControls(root,parts,err)
    cache={};saved={};leaves=0;volume=F(0)
    if not design:
        for key,vals in data['w'].items():
            pt=tuple(C.rational(v) for v in key.split(','))
            w=[C.rational(v)*WQ for v in vals]
            assert len(w)==len(parts)-1 and all(v.denominator==1 and abs(v)<2**49 for v in w)
            cache[pt]=np.array(list(map(int,w)),np.int64)
    def visit(net,ts,us,err,depth,node):
        nonlocal leaves,volume
        if design or node==2 or isinstance(node,dict):
            pts=[(t,u) for t in ts for u in us]
            for p,(i,j) in zip(pts,((0,0),(0,-1),(-1,0),(-1,-1))):
                if p not in cache:
                    if not design:raise ValueError('missing vertex')
                    try:cache[p]=witness(net[i,j],parts)
                    except ArithmeticError as ex:raise ArithmeticError(f'{ex} at sector {which} {p}') from ex
            mat,b=matrices(net,parts,[cache[p] for p in pts],err)
            if design:
                tag=2 if C.positive(mat,b) else gram.design(mat,b)
            elif node==2:
                assert C.positive(mat,b);tag=2
            else:
                gram.replay(node,mat,b);tag=node
            if tag:
                saved.update((p,cache[p]) for p in pts)
                leaves+=1;volume+=F(1,2**depth)
                if design and leaves%200==0: print('sector',which,'boxes',leaves,'volume',float(volume),flush=True)
                return tag
            if not design:raise ArithmeticError('nonpositive box')
        if depth>46:
            score=gram.score(mat,b).min()/2.**BITS
            raise ArithmeticError(f'unresolved sector {which}, strip {band}, box {ts} {us}, '
                                  f'bounded control margin {score}, error {b/2.**BITS}')
        if design:
            grid=mat.reshape(DT+2,DU+2,-1)
            def deficit(edges):
                s=0.
                for bb in range(len(C.blocks)):
                    m=C.unpack(edges,bb).astype(float)
                    scale=np.maximum(np.abs(np.diagonal(m,axis1=1,axis2=2)).max(0),1.)**-.5
                    least=np.linalg.eigvalsh(m*scale[:,None]*scale[None,:])[:,0].min()
                    s=max(s,-least)
                return s
            angular=deficit(grid[[0,-1]].reshape(-1,grid.shape[-1]))
            radial=deficit(grid[:,[0,-1]].reshape(-1,grid.shape[-1]))
            axis=int(angular>radial) if max(angular,radial)>1e-10 else int(ts[1]-ts[0]<us[1]-us[0])
        else:
            assert type(node) is list and len(node)==3 and type(node[0]) is int and node[0] in (0,1)
            axis=node[0]
        domain=[ts,us];pair=domain[axis];mid=sum(pair)/2
        nets=split(net,axis);branches=[]
        for i,q in enumerate(((pair[0],mid),(mid,pair[1]))):
            dom=domain[:];dom[axis]=q
            branches.append(visit(nets[i],*dom,err+(DU if axis else DT),depth+1,None if design else node[i+1]))
        return [axis]+branches
    tree=visit(root,(F(0),F(1)),(F(0),F(1)),err,0,None if design else data['tree'])
    assert volume==1
    if not design:assert cache.keys()==saved.keys()
    print('EXACT sector',which,leaves,'boxes',len(saved),'vertices',flush=True)
    return dict(tree=tree,w={','.join(map(rat,p)):[rat(F(int(x),WQ)) for x in v] for p,v in saved.items()})


def main(design,only=None):
    balanced4.select()
    allfields=R.full_model(with_free=True)
    skew=[Quad(F(a),F(b)) for a,b in json.loads(R.S.ART.read_text())['skew']]
    central=F(1,2**max(R.check_block(m) for _,m in R.dilations(allfields[0],skew)))/WIDTH
    projected=project(allfields)
    for which in (range(3) if only is None else (only,)):
        start=central
        while start<1:
            end=min(8*start,F(1))
            path=Path(f'cartan4_sector_{which}_{start.denominator}.json')
            fresh=design and not path.exists()
            data=None if fresh else json.loads(path.read_text())
            if not fresh:assert data['sector']==which and data['band']==list(map(rat,(start,end))) and data['radius']==rat(WIDTH)
            out=run_sector(which,projected,data,fresh,(start,end))
            if fresh:
                out.update(sector=which,band=list(map(rat,(start,end))),radius=rat(WIDTH))
                path.write_text(json.dumps(out,separators=(',',':'))+'\n')
            start=end
    if only is None:print('EXACT closed near square, half-width',WIDTH,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--design',action='store_true')
    p.add_argument('--sector',type=int,choices=range(3))
    args=p.parse_args();main(args.design,args.sector)
