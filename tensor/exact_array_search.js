/* Integer search for exact two-row factor arrays. Node.js, no packages. */
"use strict";
function gcd(a,b) { while (b) { const c=a%b; a=b; b=c; } return a; }
function spftab(n) {
    const s=Int32Array.from({length:n+1},(_,i)=>i);
    for(let i=2;i*i<=n;i++) if(s[i]===i)
        for(let j=i*i;j<=n;j+=i) if(s[j]===j) s[j]=i;
    return s;
}
function generate(maxN,balanced=false) {
    const M=Math.floor(Math.sqrt(maxN*(maxN-1)*(maxN-2)+1));
    const spf=spftab(M+1), bad=new Uint8Array(maxN+1), scalar=new Uint8Array(maxN+1);
    const prime=x=>x>2 && spf[x]===x;
    for(let a=1;a<=maxN;a++) {
        let r=a,s=0; bad[a]=1;
        while(r>1) {
            let p=spf[r]; r/=p; s++;
            if(p>2 && r%p && a!==p) bad[a]=0;
            while(r%p===0) r/=p;
        }
        scalar[a]=+(s<=1);
    }
    function witness(a,b,c,m) {
        if(bad[a]+bad[b]+bad[c]>1) return;
        const X=m+1,t=[a,b,c],lo=X%4===2,
              roots=t.map(x=>gcd(X,x/(x&-x)));
        for(let l=(m%2?0:-1);l<(m%2?3:0);l++) {
            if(l>=0 && t[l]%4!==2) continue;
            let sx=1,score=0,flags=0, top=[];
            for(let i=0;i<3;i++) {
                const z=t[i], u=roots[i]*(l>=0 && ((l===i)===lo)? z&-z :1), v=z/u;
                if(u===1 || v===1) { if(!scalar[z]) break; }
                else if(prime(u)||prime(v)) {
                    score++;
                    if(prime(u)) flags|=1;
                    if(prime(v)) flags|=2;
                }
                top.push(u); sx*=u;
            }
            if(top.length===3 && sx===X && score>=2 && (!balanced || flags===3)) return top;
        }
    }
    const byC=Array.from({length:maxN+1},()=>[]);
    const fs=[],ds=[];
    function divisors(m) {
        fs.length=0;ds.length=0;
        for(let t=m-1;t<=m+1;t+=2) {
            let r=t;
            while(r>1) { const p=spf[r]; if(p>maxN) return false; fs.push(p); r/=p; }
        }
        fs.sort((a,b)=>a-b);
        ds.push(1);
        for(let i=0;i<fs.length;) {
            const p=fs[i], n=ds.length;
            let s=1;
            while(i<fs.length && fs[i]===p) {
                i++; s*=p;
                if(s<=maxN) for(let j=0;j<n;j++) if(ds[j]*s<=maxN) ds.push(ds[j]*s);
            }
        }
        ds.sort((a,b)=>a-b);return true;
    }
    let cnt=0;
    for(let m=3;m<=M;m++) {
        if(!divisors(m)) continue;
        const T=m*m-1;
        for(let i=0;i<ds.length;i++) {
            const a=ds[i]; if(a*a*a>=T) break;
            const BC=T/a; if(BC>maxN*(maxN-1)) continue;
            for(let j=i+1;j<ds.length;j++) {
                const b=ds[j]; if(b*b>=BC) break;
                if(b*maxN<BC || BC%b) continue;
                const c=BC/b, w=witness(a,b,c,m);
                if(w) { byC[c].push([a,b,c,...w]); cnt++; }
            }
        }
    }
    return {bad,edges:byC.flat(),cnt};
}
function prune(N,edges,bad) {
    let left=new Set(Array.from({length:N},(_,i)=>i+1)), chosen=[];
    let e=edges.filter(t=>t[2]<=N);
    while(left.size) {
        const d=new Int32Array(N+1), last=new Int32Array(N+1);
        let quota=left.size/3;
        for(const v of left) quota-=bad[v];
        if(quota<0) return ["bad",...chosen];
        if(!quota) e=e.filter(t=>bad[t[0]]||bad[t[1]]||bad[t[2]]);
        for(let i=0;i<e.length;i++) for(let j=0;j<3;j++) {
            const v=e[i][j];d[v]++;last[v]=i;
        }
        let single=-1;
        for(const v of left) {
            if(d[v]===0) return ["isolated",v,...chosen];
            if(d[v]===1 && single<0) single=v;
        }
        if(single<0) return ["open",e.length,left.size,quota,...chosen];
        const t=e[last[single]];
        chosen.push([single,t.slice(0,3)]);
        for(let j=0;j<3;j++) left.delete(t[j]);
        e=e.filter(([a,b,c])=>left.has(a)&&left.has(b)&&left.has(c));
    }
    return ["solved",...chosen];
}

function solve(N,edges,bad,seed=1234,limit=50000,warm=null) {
    let K=0;
    while(K<edges.length && edges[K][2]<=N)K++;
    const deg=new Int32Array(N+1),free=new Uint8Array(N+1).fill(1),
        adj=Array.from({length:N+1},()=>[]), active=new Uint8Array(K).fill(1),
        costly=new Uint8Array(K), allGood=[];
    let slack=N/3;
    for(let v=1;v<=N;v++)slack-=bad[v];
    if(slack<0) return {impossible:true,nodes:0};
    for(let i=0;i<K;i++) {
        let t=edges[i];
        if(!bad[t[0]]&&!bad[t[1]]&&!bad[t[2]]) { costly[i]=1;allGood.push(i); }
        for(let j=0;j<3;j++){const v=t[j];adj[v].push(i);deg[v]++;}
    }
    const stack=[],chosen=[];
    function remove(i) {
        if(!active[i])return;
        active[i]=0; stack.push(i);
        const t=edges[i];
        for(let j=0;j<3;j++)deg[t[j]]--;
    }
    function restore(saved) {
        while(stack.length>saved){
            const i=stack.pop(),t=edges[i];active[i]=1;
            for(let j=0;j<3;j++)deg[t[j]]++;
        }
    }
    function rnd() {
        seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)/4294967296;
    }
    if(!slack) for(const i of allGood)remove(i);
    let nodes=0, best=0;
    function rec() {
        if(++nodes>limit)return false;
        if(chosen.length>best) best=chosen.length;
        if(chosen.length*3===N) return true;
        let v=-1,d=1<<29;
        for(let u=1;u<=N;u++) if(free[u] && deg[u]<d) {
            d=deg[u];v=u;if(!d)return false;
        }
        const opts=[];
        for(const i of adj[v])if(active[i]) {
            const e=edges[i];
            let price=0;
            for(let j=0;j<3;j++)if(e[j]!==v)price+=1/deg[e[j]];
            let score=N===423 ? -price*(.9+.2*rnd())+.002*rnd() :
                    -price + .004*rnd() + (.015*rnd()-.005)*(costly[i]?1:0);
            if(warm && warm.has(i))score-=1e4;
            opts.push([score,i]);
        }
        opts.sort((a,b)=>a[0]-b[0]);
        for(const [score,i] of opts) {
            const saved=stack.length,e=edges[i];
            for(let j=0;j<3;j++){free[e[j]]=0;for(const x of adj[e[j]])remove(x);}
            if(costly[i] && --slack===0)for(const x of allGood)remove(x);
            chosen.push(i);
            if(rec())return true;
            chosen.pop();
            if(nodes>limit)return false;
            if(costly[i])slack++;
            for(let j=0;j<3;j++)free[e[j]]=1;
            restore(saved);
        }
        return false;
    }
    const found=rec();
    return {found,impossible:!found&&nodes<=limit,nodes,best,chosen:found?chosen:[]};
}

function main() {
    const fs=require("fs"), zlib=require("zlib");
    const [n0,n1] = process.argv.slice(2,4).map(Number);
    const out = process.argv[4];
    if(!n0||!n1||n0<1||n0>n1||n1>15000||!out)throw Error("node exact_array_search.js n0 n1 output-path");
    const {bad,edges}=generate(3*n1,true);
    console.log("Generated", edges.length, "edges", "through n =", n1);
    const fd=fs.openSync(out,"wx");
    let solutions=0,maxtries=0,missing=[];
    const tick=Date.now();
    for(let n=n0;n<=n1;n++) {
        if(n<140 || (n>=243 && n<=250)) continue;
        let best=0, success=false, attempts=0;
        for(let a=1;a<=500;a++) {
            const seed=n===141 ? Math.imul(a,17878723) :
                    Math.imul(a,0x9e3779b1)^Math.imul(n,0x85ebca6b);
            const r=solve(3*n,edges,bad,seed,n===141 ? 1300 : n+(a%5===0?4500:750));
            if(r.best>best)best=r.best;
            if(r.found) {
                const words=[n];
                for(const i of r.chosen) words.push(...edges[i]);
                fs.writeSync(fd,zlib.gzipSync(words.join(" ")+"\n",{level:6}));
                solutions++;success=true;attempts=a;
                if(a>maxtries || n%25===0 || n<=145) console.log(n,"tries",a,"time",(Date.now()-tick)/1000);
                maxtries=Math.max(maxtries,a);
                break;
            }
            if(r.impossible)break;
        }
        if(!success) {console.log("UNRESOLVED",n,best);missing.push(n);}
    }
    fs.closeSync(fd);
    console.log("Finished",solutions,"max attempts",maxtries,"unresolved",missing);
}
if(typeof require!=="undefined" && require.main===module)main();
