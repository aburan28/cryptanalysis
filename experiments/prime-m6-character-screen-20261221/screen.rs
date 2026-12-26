use std::collections::HashSet;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct Pt(u64, u64);
#[derive(Default)]
struct Ops { mul: u64, sqr: u64, inv: u64, legendre: u64, sqrt: u64 }
struct F { p: u64, a: u64, b: u64, ops: Ops }
impl F {
    fn m(&mut self, a: u64, b: u64) -> u64 { self.ops.mul += 1; ((a as u128*b as u128)%self.p as u128) as u64 }
    fn s(&mut self, a: u64) -> u64 { self.ops.sqr += 1; ((a as u128*a as u128)%self.p as u128) as u64 }
    fn add(&self,a:u64,b:u64)->u64 {(a+b)%self.p}
    fn sub(&self,a:u64,b:u64)->u64 {(a+self.p-b)%self.p}
    fn pow(&mut self,mut a:u64,mut e:u64)->u64 {let mut z=1; while e>0 {if e&1==1 {z=self.m(z,a)} e>>=1; if e>0 {a=self.s(a)} } z}
    fn inv(&mut self,a:u64)->u64 {self.ops.inv+=1; self.pow(a,self.p-2)}
    fn roots(&mut self,x:u64)->Vec<Pt> {
        let x2=self.s(x); let x3=self.m(x2,x); let ax=self.m(self.a,x);
        let rhs=self.add(self.add(x3,ax),self.b);
        if rhs==0 {return vec![Pt(x,0)]}
        self.ops.legendre+=1;
        if self.pow(rhs,(self.p-1)/2)!=1 {return vec![]}
        self.ops.sqrt+=1;
        let y=self.pow(rhs,(self.p+1)/4);
        assert_eq!(self.s(y),rhs);
        vec![Pt(x,y),Pt(x,self.sub(0,y))]
    }
    fn neg(&self,q:Option<Pt>)->Option<Pt> {q.map(|Pt(x,y)|Pt(x,self.sub(0,y)))}
    fn plus(&mut self,p:Option<Pt>,q:Option<Pt>)->Option<Pt> {
        let (Some(Pt(x1,y1)),Some(Pt(x2,y2)))=(p,q) else {return p.or(q)};
        if x1==x2 && self.add(y1,y2)==0 {return None}
        let slope=if x1==x2 {let x2=self.s(x1); let three_x2=self.m(3,x2); let num=self.add(three_x2,self.a); let den=self.m(2,y1); {let inverse=self.inv(den); self.m(num,inverse)}}
        else {let num=self.sub(y2,y1); let den=self.sub(x2,x1); {let inverse=self.inv(den); self.m(num,inverse)}};
        let sx=self.s(slope); let x3=self.sub(self.sub(sx,x1),x2);
        let delta=self.sub(x1,x3); let prod=self.m(slope,delta); let y3=self.sub(prod,y1); Some(Pt(x3,y3))
    }
}
fn mix(mut z:u64)->u64 {z=(z^(z>>30)).wrapping_mul(0xbf58476d1ce4e5b9);z=(z^(z>>27)).wrapping_mul(0x94d049bb133111eb);z^(z>>31)}
fn chars(f:&mut F,q:Option<Pt>,cs:&[u64],zeros:&mut u64)->usize {
    let Some(Pt(x,_))=q else{return 0};
    let mut out=0;
    for (i,&c) in cs.iter().enumerate() {let d=f.sub(x,c);if d==0 {*zeros+=1;continue}
        f.ops.legendre+=1;let z=f.pow(d,(f.p-1)/2);assert!(z==1||z==f.p-1);
        if z==f.p-1 {out|=1<<i}
    }
    out
}
fn nonroots(f:&mut F,k:usize)->Vec<u64>{let mut out=Vec::new();let mut c=0;
    while out.len()<k {let c2=f.s(c);let c3=f.m(c2,c);let ac=f.m(f.a,c);
        if f.add(f.add(c3,ac),f.b)!=0 {out.push(c)}c+=1}
    out
}
fn stats(labels:&[usize],k:usize)->(usize,usize,i64){let mut freq=vec![0_usize;1<<k];
    for &v in labels {freq[v]+=1} let image=freq.iter().filter(|&&v|v>0).count();
    let fibre=*freq.iter().max().unwrap();let mut max_w=0;
    for mask in 1..(1<<k) {let mut z=0_i64;for &v in labels {z+=if ((v&mask).count_ones()&1)==0 {1}else{-1}}
        max_w=max_w.max(z.abs());}
    (image,fibre,max_w)
}
fn run(p:u64,a:u64,b:u64,r:u64){
    let mut ordercheck=F{p,a,b,ops:Ops::default()};let mut order=1_u64;
    for x in 0..p {order+=ordercheck.roots(x).len() as u64}assert_eq!(order,r);
    let order_check_ms=ordercheck.ops.mul+ordercheck.ops.sqr;
    let mut setup=F{p,a,b,ops:Ops::default()};
    let mut base=Vec::new();for x in 0..p {if base.len()>=1 {let mut n=1;while n*n*n<r as usize {n+=1}if base.len()>=n {break}}
        for q in setup.roots(x){base.push(q)} }
    let mut n=1_usize;while n*n*n<r as usize {n+=1}base.truncate(n);
    let base_setup_ms=setup.ops.mul+setup.ops.sqr;
    let mut evaluator=F{p,a,b,ops:Ops::default()};let mut targets=Vec::new();
    for x in (p+1)/2..p {for q in evaluator.roots(x){if !base.contains(&q){targets.push(q);if targets.len()==8 {break}}}
        if targets.len()==8 {break}}
    assert_eq!(targets.len(),8);let evaluator_ms=evaluator.ops.mul+evaluator.ops.sqr;
    let mut k=0;while (1_usize<<(2*k))<r as usize {k+=1}
    let cs=nonroots(&mut setup,k);
    let mut zeros=0;let mut cbase=Vec::new();for &q in &base {cbase.push(chars(&mut setup,Some(q),&cs,&mut zeros))}
    let mut ctargets=Vec::new();for &q in &targets {ctargets.push(chars(&mut setup,Some(q),&cs,&mut zeros))}
    let char_setup_ms=setup.ops.mul+setup.ops.sqr-base_setup_ms;
    let mask=(1_usize<<k)-1;let nul=|q:Pt| (mix(q.0^0x6a09e667f3bcc909) as usize)&mask;
    let nbase:Vec<usize>=base.iter().copied().map(nul).collect();
    let ntargets:Vec<usize>=targets.iter().copied().map(nul).collect();
    let mut cset=vec![false;1<<k];let mut nset=vec![false;1<<k];
    for &v in &cbase {cset[v]=true}for &v in &nbase {nset[v]=true}
    let (ci,cf,cw)=stats(&cbase,k);let (ni,nf,nw)=stats(&nbase,k);
    let exact:HashSet<Pt>=base.iter().copied().collect();
    let mut f=F{p,a,b,ops:Ops::default()};let mut hits=0_u64;let mut accepted=[0_u64;2];let mut retained=[0_u64;2];
    let mut screen_ms=[0_u64;2];let mut verification_ms=[0_u64;2];let mut duplicate=0_u64;let trials=100000_u64;
    for (j,&q) in targets.iter().enumerate() {for t in 0..trials {
        let mut u=(65537_u64*t+131071*j as u64+p)%(n as u64).pow(5);
        let mut idx=[0_usize;5];for item in &mut idx {*item=(u%n as u64) as usize;u/=n as u64}
        if (0..5).any(|x|(0..x).any(|y|idx[x]==idx[y])) {duplicate+=1}
        let mut cp=ctargets[j];let mut np=ntargets[j];for &i in &idx {cp^=cbase[i];np^=nbase[i]}
        let keep=[cset[cp],nset[np]];for z in 0..2 {if keep[z]{accepted[z]+=1}}
        let before=f.ops.mul+f.ops.sqr;let mut residual=Some(q);
        for &i in &idx {residual=f.plus(residual,f.neg(Some(base[i])))}
        let after=f.ops.mul+f.ops.sqr;for z in 0..2 {if keep[z]{screen_ms[z]+=after-before}}
        let hit=residual.is_some_and(|v|exact.contains(&v));if hit {hits+=1;for z in 0..2 {if keep[z]{retained[z]+=1}}
            if keep[0]||keep[1] {let verify_before=f.ops.mul+f.ops.sqr;let last=residual.unwrap();let mut sum=Some(last);for &i in &idx {sum=f.plus(sum,Some(base[i]))}assert_eq!(sum,Some(q));let verify_cost=f.ops.mul+f.ops.sqr-verify_before;for z in 0..2 {if keep[z]{verification_ms[z]+=verify_cost}}}
        }
    }}
    let audit_ms=f.ops.mul+f.ops.sqr;let probes=trials*targets.len() as u64;
    for (z,name) in ["character","xhash_null"].iter().enumerate(){let (image,fibre,walsh,setup_ms)=if z==0 {(ci,cf,cw,char_setup_ms)}else{(ni,nf,nw,0)};
        let setup_total_ms=base_setup_ms+setup_ms;
        let per_trial=(screen_ms[z] as f64)/(probes as f64);
        let p_rel=(retained[z] as f64)/(probes as f64);
        let row_proxy=if retained[z]>0 {(setup_total_ms as f64)+(per_trial/p_rel)*(n as f64)+(verification_ms[z] as f64/retained[z] as f64)*(n as f64)}else{f64::INFINITY};
        println!("arm={name} p={p} r={r} B={n} k={k} targets=8 probes={probes} base_setup_ms={base_setup_ms} label_setup_ms={setup_ms} evaluator_target_ms={evaluator_ms} order_check_ms={order_check_ms} audit_ms={audit_ms} full_hits={hits} accepted={} retained={} screen_ms={} verification_ms={} duplicate_5tuples={duplicate} zero_symbols={zeros} image={image} largest_fibre={fibre} max_nonzero_walsh={walsh} p_rel={p_rel:.8} retained_fraction={:.8} row_proxy_ms={row_proxy:.2} xor_ops={} label_lookups={probes} peak_label_slots={} peak_points={} exact_lookup_calls={} null_hash_calls={}",accepted[z],retained[z],screen_ms[z],verification_ms[z],retained[z] as f64/hits as f64,5*probes,1<<k,n+8,accepted[z],if z==0 {0}else{(n+8) as u64});
    }
}
fn main(){for (p,a,b,r) in [(2579,983,1748,2621),(33647,24268,14204,33547),(63211,54713,13500,63647)]{run(p,a,b,r)}}
