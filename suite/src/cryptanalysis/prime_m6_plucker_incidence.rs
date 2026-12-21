//! Frozen component screen for the Plucker-incidence six-summand screen.
//! Compile as the suite example or directly with rustc and the suite's sha2 dependency.
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};

const MASTER: &str = "68b323e2a495d9dc9be7073ebc2862d30b2b9fbf66bc4a9296263c1f99c72aac";

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Point { O, P(i64, i64) }

#[derive(Clone, Copy)]
struct Curve { p: i64, a: i64, b: i64, r: u64, n: usize }

#[derive(Clone, Copy, Default)]
struct Ops { a: u64, m: u64, s: u64, i: u64, leg: u64, sqrt: u64, ga: u64, dbl: u64, inverse: u64, identity: u64 }

impl Ops {
    fn total(self) -> u64 { self.a + self.m + self.s }

}

fn norm(x:i64,p:i64)->i64 {x.rem_euclid(p)}
fn fa(x:i64,y:i64,p:i64,o:&mut Ops)->i64 {o.a+=1;norm(x+y,p)}
fn fs(x:i64,p:i64,o:&mut Ops)->i64 {o.s+=1;norm(x*x,p)}
fn fm(x:i64,y:i64,p:i64,o:&mut Ops)->i64 {o.m+=1;norm(x*y,p)}
fn fpow(mut x:i64,mut e:u64,p:i64,o:&mut Ops)->i64 {
    let mut z=1;
    while e>0 {if e&1!=0 {z=fm(z,x,p,o);} e>>=1; if e>0 {x=fs(x,p,o);}}
    z
}
fn fi(x:i64,p:i64,o:&mut Ops)->i64 {assert_ne!(x,0);o.i+=1;fpow(x,(p-2) as u64,p,o)}
fn neg(x:Point,p:i64)->Point {match x {Point::O=>Point::O,Point::P(a,b)=>Point::P(a,norm(-b,p))}}

fn add(c:Curve,x:Point,y:Point,o:&mut Ops)->Point {
    o.ga+=1;
    match (x,y) {
        (Point::O,z)|(z,Point::O)=>{o.identity+=1;z}
        (Point::P(x1,y1),Point::P(x2,y2))=>{
            if x1==x2 && norm(y1+y2,c.p)==0 {o.inverse+=1;return Point::O;}
            let slope=if x1==x2 {
                o.dbl+=1;
                let x1s=fs(x1,c.p,o);
                let num=fa(fm(3,x1s,c.p,o),c.a,c.p,o);
                let den=fm(2,y1,c.p,o);
                fm(num,fi(den,c.p,o),c.p,o)
            } else {
                let num=fa(y2,-y1,c.p,o);
                let den=fa(x2,-x1,c.p,o);
                fm(num,fi(den,c.p,o),c.p,o)
            };
            let x3=fa(fa(fs(slope,c.p,o),-x1,c.p,o),-x2,c.p,o);
            let y3=fa(fm(slope,fa(x1,-x3,c.p,o),c.p,o),-y1,c.p,o);
            Point::P(x3,y3)
        }
    }
}
fn mul(c:Curve,mut k:u64,mut x:Point,o:&mut Ops)->Point {
    let mut z=Point::O;
    while k>0 {if k&1!=0 {z=add(c,z,x,o);}k>>=1;if k>0{x=add(c,x,x,o);}}
    z
}
fn point_at_x(c:Curve,x:i64,o:&mut Ops)->Option<Point> {
    let x2=fs(x,c.p,o);
    let x3=fm(x2,x,c.p,o);
    let rhs=fa(fa(x3,fm(c.a,x,c.p,o),c.p,o),c.b,c.p,o);
    if rhs==0 {return Some(Point::P(x,0));}
    o.leg+=1;
    if fpow(rhs,((c.p-1)/2) as u64,c.p,o)!=1 {return None;}
    o.sqrt+=1;
    let mut y=fpow(rhs,((c.p+1)/4) as u64,c.p,o);
    assert_eq!(fs(y,c.p,o),rhs);
    if y&1!=0 {y=c.p-y;}
    Some(Point::P(x,y))
}
fn hmac(key:&[u8],msg:&[u8])->[u8;32] {
    let mut inner=[0x36u8;64];let mut outer=[0x5cu8;64];
    for (j,v) in key.iter().enumerate(){inner[j]^=v;outer[j]^=v;}
    let mut h=Sha256::new();h.update(inner);h.update(msg);let ih=h.finalize();
    let mut h=Sha256::new();h.update(outer);h.update(ih);
    h.finalize().into()
}
fn child(rung:usize,phase:&str,case:usize)->[u8;32] {
    let key=hex_bytes(MASTER);
    let label=format!("prime-m6-plucker-incidence-20261221/v1|rung={rung}|phase={phase}|case={case}");
    hmac(&key,label.as_bytes())
}
fn hex_bytes(s:&str)->Vec<u8> {
    s.as_bytes().chunks_exact(2).map(|b|u8::from_str_radix(std::str::from_utf8(b).unwrap(),16).unwrap()).collect()
}
fn draw(n:u64,key:&[u8],counter:&mut u64)->u64 {
    assert!(n>0);
    // Rejection of values >= floor(2^256/n)*n. The cutoff is in the final
    // n values of the 256-bit range, so only an all-ones 192-bit prefix can
    // reach it on this panel (n < 2^64).
    let mut limit_remainder=1u128;
    for _ in 0..256 {limit_remainder=(limit_remainder*2)%u128::from(n);}
    loop {
        let block=hmac(key,&counter.to_be_bytes());*counter+=1;
        let mut rem=0u128;
        for b in block {rem=(rem*256+u128::from(b))%u128::from(n);}
        let all_ones=block[..24].iter().all(|&b|b==255);
        let low=u64::from_be_bytes(block[24..32].try_into().unwrap());
        if limit_remainder==0 || !all_ones || low < (u64::MAX-(limit_remainder as u64)+1) {return rem as u64;}
    }
}

fn modmul(a:u64,b:u64,r:u64)->u64 {((a as u128*b as u128)%r as u128) as u64}
fn modpow(mut x:u64,mut e:u64,r:u64)->u64 {let mut z=1;while e>0 {if e&1!=0 {z=modmul(z,x,r);}e>>=1;if e>0{x=modmul(x,x,r);}}z}
fn rank(mut rows:Vec<Vec<u64>>,r:u64)->usize {
    if rows.is_empty(){return 0;}let cols=rows[0].len();let mut piv=0;
    for j in 0..cols {if piv==rows.len(){break;}
        let Some(t)=(piv..rows.len()).find(|&k|rows[k][j]!=0) else {continue};rows.swap(piv,t);
        let inv=modpow(rows[piv][j],r-2,r);for k in j..cols {rows[piv][k]=modmul(rows[piv][k],inv,r);}
        for i in 0..rows.len() {if i==piv{continue;}let factor=rows[i][j];
            for k in j..cols {rows[i][k]=(rows[i][k]+r-modmul(factor,rows[piv][k],r))%r;}
        }piv+=1;
    }piv
}
fn eval(c:Curve,p:Point,o:&mut Ops)->[i64;7] {
    let Point::P(x,y)=p else {panic!("projective infinity requires direct fallback")};
    let x2=fs(x,c.p,o);let x3=fm(x2,x,c.p,o);let xy=fm(x,y,c.p,o);let x2y=fm(x2,y,c.p,o);
    [1,x,y,x2,xy,x3,x2y]
}
fn cols3()->Vec<[usize;3]> {let mut v=Vec::new();for i in 0..7 {for j in i+1..7 {for k in j+1..7 {v.push([i,j,k]);}}}assert_eq!(v.len(),35);v}
fn comp(s:[usize;3])->[usize;4] {let mut out=[0;4];let mut j=0;for x in 0..7 {if !s.contains(&x) {out[j]=x;j+=1;}}out}
fn determinant3(a:[i64;7],b:[i64;7],c:[i64;7],s:[usize;3],curve:Curve,o:&mut Ops)->i64 {
    let [i,j,k]=s;let p=curve.p;
    let t1=fa(fm(b[j],c[k],p,o),-fm(b[k],c[j],p,o),p,o);
    let t2=fa(fm(b[i],c[k],p,o),-fm(b[k],c[i],p,o),p,o);
    let t3=fa(fm(b[i],c[j],p,o),-fm(b[j],c[i],p,o),p,o);
    fa(fa(fm(a[i],t1,p,o),-fm(a[j],t2,p,o),p,o),fm(a[k],t3,p,o),p,o)
}
fn triples(n:usize)->Vec<[usize;3]> {let mut v=Vec::new();for i in 0..n {for j in i+1..n {for k in j+1..n {v.push([i,j,k]);}}}v}
fn triple_features(c:Curve,f:&[Point],ti:&[[usize;3]],cs:&[[usize;3]],o:&mut Ops)->Vec<[i64;35]> {
    let evals:Vec<_>=f.iter().map(|&p|eval(c,p,o)).collect();
    ti.iter().map(|ix| {let mut out=[0;35];for (k,&s) in cs.iter().enumerate(){out[k]=determinant3(evals[ix[0]],evals[ix[1]],evals[ix[2]],s,c,o);}out}).collect()
}
fn contracted(c:Curve,feat:&[[i64;35]],target:[i64;7],cs:&[[usize;3]],loc:&HashMap<[usize;3],usize>,o:&mut Ops)->Vec<[i64;35]> {
    feat.iter().map(|right| {let mut out=[0;35];
        for (k,&s) in cs.iter().enumerate() {
            let cp=comp(s);let mut v=0;
            for j in 0..4 {let mut rem=[0;3];let mut h=0;for (t,&x) in cp.iter().enumerate(){if t!=j{rem[h]=x;h+=1;}}
                let prod=fm(target[cp[j]],right[loc[&rem]],c.p,o);
                v=fa(v,if (3+j)%2==0{prod}else{-prod},c.p,o);
            }
            if (3+s.iter().sum::<usize>())%2!=0 {v=fa(0,-v,c.p,o);}
            out[k]=v;
        }out
    }).collect()
}
fn dot(c:Curve,a:&[i64;35],b:&[i64;35],o:&mut Ops)->i64 {
    let mut z=0;for j in 0..35 {z=fa(z,fm(a[j],b[j],c.p,o),c.p,o);}z
}
fn det7(c:Curve,rows:[[i64;7];7],o:&mut Ops)->i64 {
    let mut m=rows;let mut z=1;
    for j in 0..7 {
        let Some(pivot)=(j..7).find(|&i|m[i][j]!=0) else{return 0};
        if pivot!=j {m.swap(j,pivot);z=norm(-z,c.p);}
        let x=m[j][j];z=fm(z,x,c.p,o);let inv=fi(x,c.p,o);
        for i in j+1..7 {let f=fm(m[i][j],inv,c.p,o);
            for k in j..7 {m[i][k]=fa(m[i][k],-fm(f,m[j][k],c.p,o),c.p,o);}
        }
    }z
}
fn scan_sixes<F:FnMut([usize;6])->bool>(n:usize,mut visit:F) {
    for i in 0..n {for j in i+1..n {for k in j+1..n {for l in k+1..n {for m in l+1..n {for t in m+1..n {
        if visit([i,j,k,l,m,t]) {return;}
    }}}}}}
}
fn six_sum(c:Curve,f:&[Point],ix:[usize;6],o:&mut Ops)->Point {ix.into_iter().fold(Point::O,|z,i|add(c,z,f[i],o))}
fn base(c:Curve,o:&mut Ops)->(Point,Vec<Point>,Point,usize) {
    let g=(0..c.p).find_map(|x|point_at_x(c,x,o)).unwrap();let mut f=Vec::new();let mut rejected=0;
    for x in 0..c.p/3 {if f.len()==c.n{break;}
        if let Some(p)=point_at_x(c,x,o){if p==g||f.contains(&p)||f.contains(&neg(p,c.p)){rejected+=1;}else{f.push(p);}}
        else{rejected+=1;}
    }assert_eq!(f.len(),c.n);
    let q=(2*c.p/3..c.p).filter_map(|x|point_at_x(c,x,o)).find(|&p|p!=g&&p!=neg(g,c.p)&&!f.contains(&p)&&!f.contains(&neg(p,c.p))).unwrap();
    (g,f,q,rejected)
}
fn load_panel()->Vec<Curve> {
    let raw=std::fs::read_to_string("research/prime_m6_plucker_incidence_20261221/PANEL.json").unwrap();
    let v:serde_json::Value=serde_json::from_str(&raw).unwrap();
    v["curves"].as_array().unwrap().iter().map(|x|Curve{p:x["p"].as_i64().unwrap(),a:x["a"].as_i64().unwrap(),b:x["b"].as_i64().unwrap(),r:x["r"].as_u64().unwrap(),n:x["n"].as_u64().unwrap() as usize}).collect()
}
fn row(c:Curve,ix:[usize;6],b:u64)->Vec<u64> {let mut v=vec![0;c.n+1];for i in ix {v[i]+=1;}v[c.n]=c.r-b;v}
fn labels(c:Curve,g:Point,o:&mut Ops)->HashMap<Point,u64> {
    let mut map=HashMap::new();let mut p=Point::O;
    for k in 0..c.r {assert!(map.insert(p,k).is_none());p=add(c,p,g,o);}
    assert_eq!(p,Point::O);map
}
fn triple_indices(n:usize)->(Vec<[usize;3]>,HashMap<[usize;3],usize>) {
    let triples=triples(n);let map=triples.iter().enumerate().map(|(i,&x)|(x,i)).collect();(triples,map)
}
fn emit_ledger(file:&mut std::fs::File,rung:usize,arm:&str,phase:&str,o:Ops) {
    use std::io::Write;
    writeln!(file,"{rung},{arm},{phase},{},{},{},{},{},{},{},{}",o.a,o.m,o.s,o.i,o.leg,o.sqrt,o.ga,o.total()).unwrap();
}
pub fn run() {
    use std::io::Write;
    let panel=load_panel();assert_eq!(panel.len(),4);let columns=cols3();
    let colmap:HashMap<[usize;3],usize>=columns.iter().enumerate().map(|(i,&x)|(x,i)).collect();
    println!("rung,arm,p,r,n,six_subsets,support,p_rel,hits,native_rank,common_rank,setup_fp,source_fp,query_fp,verify_fp,setup_ga,source_ga,query_ga,verify_ga,query_m,query_s,query_a,query_i,tests,feature_entries,false_zeros,exception_fallbacks,diag_fp");
    let mut detail=std::fs::File::create("research/prime_m6_plucker_incidence_20261221/raw_rows.csv").unwrap();
    writeln!(detail,"rung,arm,case,a,b,hit,tests,false_zeros,exception,row").unwrap();
    let mut ledger=std::fs::File::create("research/prime_m6_plucker_incidence_20261221/cost_ledger.csv").unwrap();
    writeln!(ledger,"rung,arm,phase,A,M,S,I,legendre,sqrt,group_add,fp_total").unwrap();
    for (rung,c) in panel.into_iter().enumerate() {
        assert_eq!(c.p%4,3);assert_ne!(c.p as u64,c.r);let mut bcost=Ops::default();let (g,f,q,_rejects)=base(c,&mut bcost);
        let mut diag=Ops::default();assert_eq!(mul(c,c.r,g,&mut diag),Point::O);
        for &pt in &f {assert_eq!(mul(c,c.r,pt,&mut diag),Point::O);}
        assert_eq!(mul(c,c.r,q,&mut diag),Point::O);
        let (ti,loc)=triple_indices(c.n);let mut csetup=Ops::default();let features=triple_features(c,&f,&ti,&columns,&mut csetup);
        let mut dsetup=Ops::default();let points:Vec<_>=ti.iter().map(|&ix|add(c,add(c,f[ix[0]],f[ix[1]],&mut dsetup),f[ix[2]],&mut dsetup)).collect();
        let mut buckets:HashMap<Point,Vec<usize>>=HashMap::new();for (i,&pt) in points.iter().enumerate(){buckets.entry(pt).or_default().push(i);}
        let mut sources=Vec::new();let mut sourceop=Ops::default();
        for case in 0..128 {let key=child(rung,"source",case);let mut ctr=0;
            let a=draw(c.r,&key,&mut ctr);let b=1+draw(c.r-1,&key,&mut ctr);
            let s=add(c,mul(c,a,g,&mut sourceop),mul(c,b,q,&mut sourceop),&mut sourceop);
            sources.push((a,b,s));
        }
        let mut cquery=Ops::default();let mut cverify=Ops::default();let mut dquery=Ops::default();let mut dverify=Ops::default();
        let mut crows=Vec::new();let mut drows=Vec::new();let mut ccases=Vec::new();let mut dcases=Vec::new();let mut cflags=Vec::new();let mut chits=0;let mut dhits=0;
        let mut ctests=0;let mut dtests=0;let mut false_zeros=0;let mut fallbacks=0;
        for (case,&(a,b,s)) in sources.iter().enumerate() {
            let exceptional=s==Point::O || f.contains(&neg(s,c.p));if exceptional {fallbacks+=1;}
            let contracted_features=if exceptional{Vec::new()}else{contracted(c,&features,eval(c,neg(s,c.p),&mut cquery),&columns,&colmap,&mut cquery)};
            let mut cfound=None;let mut ctested=0;let mut cfalse=0;
            scan_sixes(c.n,|ix| {ctested+=1;
                if exceptional {if six_sum(c,&f,ix,&mut cquery)==s {cfound=Some(ix);return true;}return false;}
                let li=loc[&[ix[0],ix[1],ix[2]]];let ri=loc[&[ix[3],ix[4],ix[5]]];
                if dot(c,&features[li],&contracted_features[ri],&mut cquery)==0 {
                    if six_sum(c,&f,ix,&mut cverify)==s {cfound=Some(ix);return true;}cfalse+=1;
                }false
            });ctests+=ctested;false_zeros+=cfalse;
            let mut dfound=None;let mut dtested=0;
            for (ri,&right) in points.iter().enumerate() {
                dtested+=1;let need=add(c,s,neg(right,c.p),&mut dquery);
                if let Some(bucket)=buckets.get(&need) {for &li in bucket {
                    let l=ti[li];let rr=ti[ri];if l.iter().any(|x|rr.contains(x)){continue;}
                    let mut ix=[l[0],l[1],l[2],rr[0],rr[1],rr[2]];ix.sort();
                    assert_eq!(six_sum(c,&f,ix,&mut dverify),s);dfound=Some(ix);break;
                }}if dfound.is_some(){break;}
            }dtests+=dtested;
            assert_eq!(cfound.is_some(),dfound.is_some(),"paired full-point hit disagreement");
            cflags.push(cfound.is_some());
            if let Some(ix)=cfound {chits+=1;ccases.push(case);crows.push(row(c,ix,b));}
            if let Some(ix)=dfound {dhits+=1;dcases.push(case);drows.push(row(c,ix,b));}
            let cs=crows.last().filter(|_|cfound.is_some()).map(|v|v.iter().map(u64::to_string).collect::<Vec<_>>().join(":")).unwrap_or_default();
            let ds=drows.last().filter(|_|dfound.is_some()).map(|v|v.iter().map(u64::to_string).collect::<Vec<_>>().join(":")).unwrap_or_default();
            writeln!(detail,"{rung},plucker,{case},{a},{b},{},{ctested},{cfalse},{},{}",u8::from(cfound.is_some()),u8::from(exceptional),cs).unwrap();
            writeln!(detail,"{rung},direct,{case},{a},{b},{},{dtested},0,0,{}",u8::from(dfound.is_some()),ds).unwrap();
        }
        let mut support=HashSet::new();let mut subset_count=0;
        scan_sixes(c.n,|ix|{subset_count+=1;support.insert(six_sum(c,&f,ix,&mut diag));false});
        let lab=labels(c,g,&mut diag);let mut scalar_support=HashSet::new();
        scan_sixes(c.n,|ix|{let v=ix.into_iter().fold(0u64,|acc,i|(acc+lab[&f[i]])%c.r);scalar_support.insert(v);false});
        assert_eq!(support.len(),scalar_support.len(),"independent scalar support replay");
        for (case,&(_,_,s)) in sources.iter().enumerate(){assert_eq!(cflags[case],support.contains(&s),"exact-support completeness");}
        for &(a,b,s) in &sources {assert_eq!((a+modmul(b,lab[&q],c.r))%c.r,lab[&s]);}
        for (&case,r) in ccases.iter().zip(crows.iter()).chain(dcases.iter().zip(drows.iter())) {
            let (a,b,_)=sources[case];assert_eq!(r[c.n],c.r-b);
            let lhs=(0..c.n).fold(modmul(r[c.n],lab[&q],c.r),|z,i|(z+modmul(r[i],lab[&f[i]],c.r))%c.r);
            assert_eq!(lhs,a,"independent exact-case row scalar identity");
        }
        let common:Vec<Vec<u64>>=crows.iter().filter(|x|drows.contains(*x)).cloned().collect();let common_rank=rank(common,c.r);
        let cr=rank(crows,c.r);let dr=rank(drows,c.r);
        let mut detchecks=0;
        for &(_,_,s) in sources.iter().take(4) {if s==Point::O || f.contains(&neg(s,c.p)) {continue;}
            let cv=contracted(c,&features,eval(c,neg(s,c.p),&mut diag),&columns,&colmap,&mut diag);
            let mut localchecks=0;scan_sixes(c.n,|ix| {if localchecks>=16{return true;}let li=loc[&[ix[0],ix[1],ix[2]]];let ri=loc[&[ix[3],ix[4],ix[5]]];
                let lhs=dot(c,&features[li],&cv[ri],&mut diag);let mut rows=[[0;7];7];
                for j in 0..6 {rows[j]=eval(c,f[ix[j]],&mut diag);}rows[6]=eval(c,neg(s,c.p),&mut diag);
                let rhs=det7(c,rows,&mut diag);assert_eq!(lhs,rhs,"Laplace sign / direct determinant mismatch");
                assert_eq!(lhs==0,six_sum(c,&f,ix,&mut diag)==s,"divisor identity mismatch");detchecks+=1;localchecks+=1;false
            });
        }
        assert_eq!(chits,dhits);let p_rel=support.len() as f64/c.r as f64;
        let setup_plucker=bcost.total()+csetup.total();let setup_direct=bcost.total()+dsetup.total();
        let peak_features=2*features.len()*35+ti.len()*3+loc.len()*3;
        println!("{rung},plucker,{},{},{},{subset_count},{},{:.9},{chits},{cr},{common_rank},{setup_plucker},{},{},{},{},{},{},{},{},{},{},{},{ctests},{peak_features},{false_zeros},{fallbacks},{}",c.p,c.r,c.n,support.len(),p_rel,sourceop.total(),cquery.total(),cverify.total(),bcost.ga+csetup.ga,sourceop.ga,cquery.ga,cverify.ga,cquery.m,cquery.s,cquery.a,cquery.i,diag.total());
        println!("{rung},direct,{},{},{},{subset_count},{},{:.9},{dhits},{dr},{common_rank},{setup_direct},{},{},{},{},{},{},{},{},{},{},{},{dtests},{},{},0,{}",c.p,c.r,c.n,support.len(),p_rel,sourceop.total(),dquery.total(),dverify.total(),bcost.ga+dsetup.ga,sourceop.ga,dquery.ga,dverify.ga,dquery.m,dquery.s,dquery.a,dquery.i,points.len()+buckets.len(),0,diag.total());
        for &(arm,phase,ops) in &[("plucker","base",bcost),("plucker","feature_setup",csetup),("plucker","source",sourceop),("plucker","query",cquery),("plucker","verify",cverify),("direct","base",bcost),("direct","triple_setup",dsetup),("direct","source",sourceop),("direct","query",dquery),("direct","verify",dverify),("shared","diagnostic",diag)] {
            emit_ledger(&mut ledger,rung,arm,phase,ops);
        }
        eprintln!("rung={rung} panel p={} r={} exact_support={} C_N6={subset_count} detchecks={detchecks} base_legendre={} base_sqrt={} candidate_exceptions={fallbacks} false_zeros={false_zeros}",c.p,c.r,support.len(),bcost.leg,bcost.sqrt);
    }
}
#[cfg(test)]mod tests {use super::*;
    #[test]fn frozen_seed_and_hmac(){let x=hmac(&[0x0b;20],b"Hi There");assert_eq!(&x[..4],&[0xb0,0x34,0x4c,0x61]);
        let key=child(0,"curve",9);let mut ctr=0;assert_eq!(draw(4099,&key,&mut ctr),3368);assert_eq!(draw(4099,&key,&mut ctr),1303);
    }
    #[test]fn plucker_laplace_and_full_point(){let c=load_panel()[0];let mut op=Ops::default();let(g,f,_,_)=base(c,&mut op);let ix=[0,1,2,3,4,5];
        let s=six_sum(c,&f,ix,&mut op);assert_ne!(s,Point::O);
        let ti=triples(c.n);let cs=cols3();let map:HashMap<_,_>=ti.iter().enumerate().map(|(i,&t)|(t,i)).collect();let colmap:HashMap<_,_>=cs.iter().enumerate().map(|(i,&t)|(t,i)).collect();
        let feat=triple_features(c,&f,&ti,&cs,&mut op);let left=map[&[0,1,2]];let right=map[&[3,4,5]];
        for target in [s,add(c,s,g,&mut op)] {let cv=contracted(c,&feat,eval(c,neg(target,c.p),&mut op),&cs,&colmap,&mut op);
            let d=dot(c,&feat[left],&cv[right],&mut op);let mut rows=[[0;7];7];for j in 0..6{rows[j]=eval(c,f[j],&mut op);}rows[6]=eval(c,neg(target,c.p),&mut op);
            assert_eq!(d,det7(c,rows,&mut op));assert_eq!(d==0,target==s);
            if target==s {rows[6]=eval(c,s,&mut op);assert_ne!(det7(c,rows,&mut op),0,"wrong target sign");}
        }
    }
    #[test]fn exceptional_branches(){let c=load_panel()[0];let mut op=Ops::default();let(g,f,q,_)=base(c,&mut op);
        assert_eq!(add(c,g,neg(g,c.p),&mut op),Point::O);assert_eq!(add(c,g,Point::O,&mut op),g);
        assert_eq!(add(c,g,g,&mut op),mul(c,2,g,&mut op));assert_ne!(q,g);
        let mut pts=[f[0],f[0],f[1],f[2],f[3],f[4],g];let mut total=pts.into_iter().fold(Point::O,|z,p|add(c,z,p,&mut op));
        if total==Point::O {pts[6]=mul(c,2,g,&mut op);total=pts.into_iter().fold(Point::O,|z,p|add(c,z,p,&mut op));}
        assert_ne!(total,Point::O);let rows=pts.map(|p|eval(c,p,&mut op));assert_eq!(det7(c,rows,&mut op),0,"raw repeated-point determinant needs jets");
        assert!(!f.contains(&neg(f[0],c.p)));assert!(f.contains(&f[0]));
        let exceptional_source=neg(f[0],c.p);assert!(f.contains(&neg(exceptional_source,c.p)));
        let all_equal=[f[0];7];let all_rows=all_equal.map(|pt|eval(c,pt,&mut op));
        assert_eq!(det7(c,all_rows,&mut op),0);assert_ne!(mul(c,7,f[0],&mut op),Point::O);
        let ev=eval(c,f[0],&mut op);assert_eq!(determinant3(ev,ev,ev,[0,1,2],c,&mut op),0);
        assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(||eval(c,Point::O,&mut op))).is_err());
        assert_eq!(neg(Point::O,c.p),Point::O);
        if let Point::P(x,y)=f[0]{if let Point::P(nx,ny)=neg(f[0],c.p){assert_eq!(x,nx);assert_ne!(y,ny);}}
        for x in 0..c.p {if let Some(Point::P(_,y))=point_at_x(c,x,&mut op){assert_ne!(y,0,"odd prime order excludes rational two-torsion");}}
        assert_eq!(rank(vec![vec![1,0],vec![0,1]],c.r),2);
    }
}
