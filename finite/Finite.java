import java.io.*;
import java.util.*;
import java.util.zip.*;

/** Generates a range certificate. Verification never trusts the search. Requires Java 17+. */
public final class Finite {
    static final long MASK = (1L<<21)-1;
    static long pair(int a,int b) {return (long)a<<21 | b;}
    static int left(long v) {return (int)(v>>>21);}
    static int right(long v){return (int)(v&MASK);}
    static long seed = 16322877;
    static int rand(int b){
        long x=seed;
        x^=x<<13; x^=x>>>7; x^=x<<17; seed=x;
        return (int)(((x>>>33)*b)>>>31);
    }
    static int root(long v) {
        long r = (long)Math.sqrt(v);
        while(r*r>v)--r;
        while((r+1)*(r+1)<=v)++r;
        return (int)r;
    }
    static long start = System.nanoTime();
    static String time(){return String.format(Locale.ROOT,"%.3fs",(System.nanoTime()-start)/1e9);}
    static char[] spf;
    static void initSieve(int t){
        if(spf!=null && spf.length>(t>>1))return;
        spf=new char[(t>>1)+2];
        for(int p=3;p<=t/p;p+=2) if(spf[p>>1]==0)
            for(int j=(p*p)>>1;j<spf.length;j+=p)if(spf[j]==0)spf[j]=(char)p;
    }
    static class Bag {
        long[] a;
        int n,count;
        Bag(int init){a = new long[init];}
        void add(long z,int max){
            count++;
            if(n>=max) {
                int p=rand(count);
                if(p<max) a[p]=z;
                return;
            }
            if(n==a.length)a=Arrays.copyOf(a,Math.min(n*2,max));
            a[n++]=z;
        }
        void shuffle(){for(int i=1;i<n;i++){int j=rand(i+1);long t=a[i];a[i]=a[j];a[j]=t;}}
    }
    static final class Graph {
        final int hi, lo, below,cap;
        final Bag[] link,cross;
        final int[] primes=new int[64],exps=new int[64];
        final long[] pows=new long[64];
        int nf;
        long internal,between,scan;
        Graph(int l,int h,int b,int c){
            hi=h;lo=l;below=b;cap=c;
            link=new Bag[hi+1];cross=new Bag[hi+1];
            for(int v=lo+1;v<=hi;v++){
                link[v]=new Bag(Math.min(32,cap));cross[v]=new Bag(8);
            }
        }
        boolean factors(int z) {
            if((z&1)==0){
                int e=Integer.numberOfTrailingZeros(z);
                if(nf!=0 && primes[0]==2) exps[0]+=e;
                else {primes[nf]=2;exps[nf++]=e;}
                z>>=e;
            }
            while(z>1){
                int p=spf[z>>1];
                if(p==0)p=z;
                if(p>hi)return false;
                int e=0;
                do{z/=p;++e;}while(z%p==0);
                int j=nf++;
                while(j>0 && primes[j-1]>p){primes[j]=primes[j-1];exps[j]=exps[j-1];--j;}
                primes[j]=p;exps[j]=e;
            }
            return true;
        }
        void add(int a,int b,int c){
            if(a==b||b==c||c==a)return;
            if(a>c){int x=c;c=a;a=x;}
            if(b>c){int x=c;c=b;b=x;}
            if(a>b){int x=b;b=a;a=x;}
            if(a>lo){
                ++internal;
                link[a].add(pair(b,c),cap);link[b].add(pair(a,c),cap);link[c].add(pair(a,b),cap);
            }else if(c>lo && b<=lo && a>below){
                ++between;
                cross[c].add(pair(a,b),Math.min(cap,144));
            }
        }
        void distribute(int i,int a,int b,int c) {
            if(i<0){add(a,b,c);return;}
            final int p=primes[i],e=exps[i];
            if(e==1){
                final int z=hi/p;
                if(a<=z)distribute(i-1,a*p,b,c);
                if(b<=z&&b!=a)distribute(i-1,a,b*p,c);
                if(c<=z&&c!=a&&c!=b)distribute(i-1,a,b,c*p);
                return;
            }
            int ua=a;
            long p1=pows[i];
            for(int r=0;r<=e;r++){
                int ub=b;
                long p2=p1;
                for(int s=0;s<=e-r;s++){
                    int t=e-r-s;
                    if((a!=b||r>=s)&&(b!=c||s>=t)&&(a!=c||r>=t)){
                        if(p2<=hi/c)distribute(i-1,ua,ub,(int)p2*c);
                    }
                    if(ub>hi/p)break;
                    ub*=p;p2/=p;
                }
                if(ua>hi/p)break;
                ua*=p;p1/=p;
            }
        }
        void generate(int stride) {
            int mmax=root((long)hi*(hi-1)*(hi-2)+1);
            int mmin=Math.max(3,root((long)(lo+1)*(below+1)*(below+2)+1));
            initSieve(mmax+2);
            for(int base=mmin;base<=mmax;base+=stride){
                int m=base+(stride>1?rand(stride):0);
                if(m>mmax)break;
                nf=0;scan++;
                if(!factors(m-1)||!factors(m+1))continue;
                for(int i=0;i<nf;i++){
                    long z=1;for(int j=0;j<exps[i];j++)z*=primes[i];pows[i]=z;
                }
                distribute(nf-1,1,1,1);
            }
            for(int x=lo+1;x<=hi;x++){link[x].shuffle();cross[x].shuffle();}
            System.err.printf("%s graph (%d,%d] scan=%d inner=%d cross=%d  %s %s%n",time(),lo,hi,scan,internal,between,stats(link),stats(cross));
        }
        String stats(Bag[] B){
            int[] arr=new int[hi-lo];int zeros=0;
            for(int i=0;i<arr.length;i++){arr[i]=B[lo+i+1].count;if(arr[i]==0)zeros++;}
            Arrays.sort(arr);
            return String.format(Locale.ROOT,"(0:%d min:%d p01:%d p10:%d p50:%d)",zeros,arr[0],arr[arr.length/100],arr[arr.length/10],arr[arr.length/2]);
        }
    }

    static void put(long[] mate,int a,int b,int c){
        mate[a]=pair(b,c);mate[b]=pair(c,a);mate[c]=pair(a,b);
    }
    static boolean live(int tag,int n) {return tag>0 ? n>=tag : n< -tag;}
    static int[] order(Bag[] bags,int l,int h){
        long[] keys=new long[h-l];
        for(int x=l+1;x<=h;x++)keys[x-l-1]=((long)bags[x].count<<32)+x;
        Arrays.sort(keys);
        int[] out=new int[keys.length];for(int i=0;i<out.length;i++)out[i]=(int)keys[i];
        return out;
    }
    static final class Bottom {
        final Graph g;
        final int[] ord,list,seen;
        final long[] mate;
        final int[][] choices;
        int work,steps,last;
        long fails,calls,cost;
        Bottom(int hi){
            g=new Graph(0,hi,0,Integer.MAX_VALUE);
            g.generate(1);
            ord=order(g.link,0,hi);list=new int[hi];mate=new long[hi+1];
            choices=new int[hi+1][];
            for(int i=1;i<=hi;i++)choices[i]=new int[g.link[i].n];
            seen=new int[hi+1];
        }
        int[] deg;int jitter;
        void update(int x,int flag){
            Bag row=g.link[x];
            for(int i=0;i<row.n;i++){
                int u=left(row.a[i]),v=right(row.a[i]);
                if((mate[u]|mate[v])==0){deg[u]+=flag;deg[v]+=flag;}
            }
        }
        boolean exact(int n){
            if(n==0)return true;
            if(++steps>work)return false;
            int u=0,x=-1,lim=Integer.MAX_VALUE;
            for(int i=0;i<n;i++){
                int v=list[i];
                if(deg[v]<lim){lim=deg[v];u=i;x=v;}
            }
            if(lim<=0)return false;
            Bag row=g.link[x];
            int sel=0;long best=Long.MAX_VALUE;
            for(int i=0;i<row.n;i++){
                long t=row.a[i];int a=left(t),b=right(t);
                if((mate[a]|mate[b])!=0)continue;
                long score=(long)(deg[a]+1)*(deg[b]+1)*(64+rand(jitter));
                if(score<best){best=score;choices[x][sel++]=choices[x][0];choices[x][0]=i;}
                else choices[x][sel++]=i;
            }
            if(sel!=lim)throw new AssertionError("degree "+x+" "+lim+" vs "+sel);
            list[u]=list[n-1];list[n-1]=x;
            for(int j=0;j<lim;j++){
                long p=row.a[choices[x][j]];
                int b=left(p),c=right(p);
                int ib=0,ic=0;while(list[ib]!=b)ib++;
                list[ib]=list[n-2];list[n-2]=b;
                while(list[ic]!=c)ic++;
                list[ic]=list[n-3];list[n-3]=c;
                mate[x]=-2;update(x,-1);mate[b]=-2;update(b,-1);mate[c]=-2;update(c,-1);
                if(exact(n-3)){put(mate,x,b,c);return true;}
                update(c,1);mate[c]=0;update(b,1);mate[b]=0;update(x,1);mate[x]=0;
                list[n-3]=list[ic];list[ic]=c;
                list[n-2]=list[ib];list[ib]=b;
                if(steps>work)break;
            }
            list[n-1]=list[u];list[u]=x;
            return false;
        }
        boolean solve(int[] cut,int n){
            calls++;
            int sz=0;
            for(int x:ord)if(live(cut[x],n))list[sz++]=x;
            if(sz%3!=0) throw new AssertionError("bad size "+sz+" n="+n);
            last=sz;
            if(sz==0)return true;
            if(deg==null)deg=new int[g.hi+1];
            for(int x:ord)mate[x]=live(cut[x],n)?0:-1;
            for(int j=0;j<sz;j++){
                int x=list[j]; Bag b=g.link[x];int d=0;
                for(int i=0;i<b.n;i++){
                    long z=b.a[i];
                    if((mate[left(z)]|mate[right(z)])==0)d++;
                }
                deg[x]=d;
            }
            for(int round=0;round<40;round++){
                jitter=round%3==0?400:round%3==1?100:2400;
                for(int x:ord)mate[x]=live(cut[x],n)?0:-1;
                if(round>0)for(int j=0;j<sz;j++){
                    int k=j+rand(Math.min(sz-j,10+sz/12));int h=list[j];list[j]=list[k];list[k]=h;
                }
                steps=0;work=round<24?50+sz/3:(round<39?320+sz/3:100000);
                if(exact(sz)){cost+=steps;return true;}
                fails++;cost+=steps;
            }
            return false;
        }
    }

    static final class Batch{
        int[] first=new int[0];
        int[] day=new int[4096], next=new int[4096];
        long[] val=new long[4096];
        int sz,base;
        void reset(int start,int end){
            if(sz>0)resetTo(0);
            base=start;
            int n=end-start+1;
            if(first.length<n)first=new int[n];
            Arrays.fill(first,-1);
        }
        void append(int s,int a,int b,int c){
            int i=s-base;
            if(sz>=day.length) {
                day=Arrays.copyOf(day,2*sz); next=Arrays.copyOf(next,2*sz);
                val=Arrays.copyOf(val,2*sz);
            }
            if(a>b){int t=a;a=b;b=t;}
            if(b>c){int t=b;b=c;c=t;}
            if(a>b){int t=a;a=b;b=t;}
            day[sz]=i;next[sz]=first[i];val[sz]=((long)a<<42)|pair(b,c);
            first[i]=sz++;
        }
        void resetTo(int k){while(sz>k){sz--;first[day[sz]]=next[sz];}}
    }
    static final Batch batch=new Batch();
    static final class Writer implements AutoCloseable{
        final DataOutputStream out;
        final long[] mate,records;
        final int[] active,stamp;
        int count,peak,peakAt,begin;
        long total;
        Writer(String name,int n0,int n1)throws IOException{
            out=new DataOutputStream(new BufferedOutputStream(new GZIPOutputStream(
                new BufferedOutputStream(new FileOutputStream(name),262144),262144),262144));
            mate=new long[3*n1+1];records=new long[n1+1];
            active=new int[3*n1+1];stamp=active.clone();begin=n0;
            out.writeInt(0x53513331);out.writeInt(n0);out.writeInt(n1);
        }
        void write(int n)throws IOException{
            int k=0,d=0;
            for(int u=batch.first[n-batch.base];u>=0;u=batch.next[u]){
                long rec=batch.val[u];
                int a=(int)(rec>>>42),b=(int)((rec>>>21)&MASK),c=right(rec);
                if(mate[a]==rec)continue;
                if(!(0<a&&a<b&&b<c&&c<=3*n))throw new AssertionError("range "+n);
                long m=(long)a*b*c+1,r=root(m);
                if(r*r!=m)throw new AssertionError("not square "+n);
                records[k++]=rec;
                for(int w=0;w<3;w++){
                    int x=(int)((rec>>>(21*w))&MASK);
                    if(active[x]==n)throw new AssertionError("double "+n+" "+x);
                    active[x]=n;
                    if(mate[x]!=0){
                        int first=(int)(mate[x]>>>42);
                        if(stamp[first]!=n){stamp[first]=n;d++;}
                    }
                }
            }
            if(k-d!=(n==begin?n:1))throw new AssertionError("missing vertex n="+n+" k="+k+" d="+d);
            out.writeInt(k);
            for(int i=0;i<k;i++){
                long rec=records[i];
                int a=(int)(rec>>>42),b=(int)((rec>>>21)&MASK),c=right(rec);
                mate[a]=mate[b]=mate[c]=rec;
                out.writeLong(rec);
            }
            total+=k;
            if(n>begin && d>peak){peak=d;peakAt=n;}count++;
        }
        public void close()throws IOException{out.close();}
    }
    static long greedySteps,restarts,badCross,badBottom,totalLeak,totalMove;
    static final class Level {
        final int hi,lo,low,depth;
        final Graph g;
        final int[] ord,xord,pool,loc,cut;
        final long[] mate;
        final Level child;
        final Bottom bottom;
        final int chunksize;
        final boolean[] used;
        long calls,redo,failed;
        int free,volume,vary;
        Level(int h,int depth,int width,int floor,int minstride){
            this.depth=depth;hi=h;
            cut=new int[h+1];
            if(h<=floor){
                lo=0;low=0;g=null;ord=xord=pool=loc=null;used=null;
                bottom=new Bottom(h);mate=bottom.mate;child=null;chunksize=1;return;
            }
            lo=h/width;
            low=lo<=floor?0:lo/width;
            int stride=Math.max(1,Math.min(minstride,(int)(h/9500.*Math.sqrt(0.7+h/34000.))));
            g=new Graph(lo,h,low,h<22000?520:340);
            g.generate(stride);
            ord=order(g.link,lo,h);xord=order(g.cross,lo,h);
            loc=new int[h+1];pool=new int[h+1];mate=new long[h+1];
            used=new boolean[lo+1];
            child=new Level(lo,depth+1,width,floor,minstride);
            chunksize=Math.max(1,1+(lo-low)/(20*(3<<depth)));
            bottom=null;
        }
        void release(int x){
            loc[x]=free;
            pool[free++]=x;
            mate[x]=0;
        }
        void take(int x){
            int z=pool[--free];loc[z]=loc[x];pool[loc[x]]=z;
        }
        void initial(int l,int r,int round){
            free=0;volume=0;vary=0;
            for(int x:ord){
                boolean a=live(cut[x],l),b=live(cut[x],r);
                mate[x]=a&&b?0:(a||b?-2:-1);
                if(a&&b)volume++;
                if(a!=b)vary++;
            }
            int tour=round%3==0?6:round%3==1?3:13;
            for(int x:ord)if(mate[x]==0){
                Bag b=g.link[x];
                int i=rand(b.n),p=0,q=0,valid=0;
                long best=Long.MAX_VALUE;
                for(int j=0;j<b.n;j++){
                    if(i>=b.n)i=0;
                    long t=b.a[i++];int u=left(t),v=right(t);
                    if((mate[u]|mate[v])!=0)continue;
                    long score=(long)(1+g.link[u].count)*(1+g.link[v].count);
                    if(score<best){p=u;q=v;best=score;}
                    if(++valid>=tour)break;
                }
                if(p>0)put(mate,x,p,q);
            }
            for(int x:ord)if(mate[x]==0)release(x);
        }
        void walk(int budget,int target){
            for(int iter=0;iter<budget && free>target;iter++){
                int x=pool[rand(free)]; Bag b=g.link[x];
                int start=rand(b.n),i=start,u=0,v=0,w=0,z=0;greedySteps++;
                boolean done=false;
                for(int j=0;j<b.n;j++){
                    if(i>=b.n)i=0;
                    long t=b.a[i++];int a=left(t),c=right(t);
                    if(mate[a]<0||mate[c]<0)continue;
                    if(mate[a]==0&&mate[c]==0){
                        take(x);take(a);take(c);put(mate,x,a,c);
                        done=true;break;
                    }
                    if(u==0 && (mate[a]==0 || mate[c]==0)){
                        u=mate[a]==0?a:c;v=u==a?c:a;
                    }
                    if(w==0 && mate[a]>0 && mate[c]>0){w=a;z=c;}
                }
                if(done)continue;
                if(u!=0){
                    long old=mate[v];take(x);take(u);
                    release(left(old));release(right(old));put(mate,x,u,v);
                }else if(w!=0 && rand(8)==0){
                    long a=mate[w],c=mate[z];take(x);
                    if(left(a)!=z&&right(a)!=z){
                        release(left(a));release(right(a));release(left(c));release(right(c));
                    }else release(left(a)==z?right(a):left(a));
                    put(mate,x,w,z);
                }
            }
        }
        // Construct a cross pair solving d*v-x*t=+-2 if direct lookup is exhausted.
        long extra(int x){
            int lim=Math.min(lo,root((long)x*lo/Math.max(1,low))+3);
            int begin=Math.max(1,root((long)x*low/lo)-2);
            int i=begin+rand(lim-begin+1);
            for(int j=begin;j<=lim;j++){
                if(i>lim)i=begin;
                int d=i++,a=x,b=d,f=0,g=1;
                while(b!=0){int h=a/b,r=a-b*h;a=b;b=r;r=f-g*h;f=g;g=r;}
                if(a>2)continue;
                int m=x/a,base=(int)Math.floorMod((long)f*(2/a),m);
                for(int dir=1;dir>=-1;dir-=2){
                    int v=dir==1?base:m-base;
                    for(;v<=lo;v+=m)if(v>low && !used[v]){
                        long u=((long)d*v-2*dir)/x*d;
                        if(u>low&&u<=lo&&u!=v&&!used[(int)u])return pair((int)u,v);
                    }
                }
            }
            return 0;
        }
        boolean bridges(int l,int r) {
            Arrays.fill(child.cut,1);
            Arrays.fill(used,false);
            for(int x:xord)if(mate[x]==-2||mate[x]==0){
                Bag b=g.cross[x];long p=0;
                for(int j=0,i=rand(b.n);j<b.n;j++){
                    if(i>=b.n)i=0;
                    long test=b.a[i++];
                    if(!used[left(test)]&&!used[right(test)]){p=test;break;}
                }
                if(p==0)p=extra(x);
                if(p==0){badCross++;return false;}
                int a=left(p),c=right(p); used[a]=used[c]=true;
                child.cut[a]=child.cut[c]=-cut[x];
                batch.append(live(cut[x],l)?l:cut[x],a,c,x);
            }
            for(int x:ord)if(mate[x]>0){
                int y=left(mate[x]),z=right(mate[x]);
                if(x<y&&x<z)batch.append(l,x,y,z);
            }
            return true;
        }
        boolean range(int l,int r) {
            calls++;
            if(bottom!=null){
                for(int n=l;n<=r;n++){
                    if(!bottom.solve(cut,n)){badBottom++;return false;}
                    for(int x:bottom.ord)if(mate[x]>0 && left(mate[x])>x && right(mate[x])>x){
                        batch.append(n,x,left(mate[x]),right(mate[x]));
                    }
                }
                return true;
            }
            int saved=batch.sz;
            int attempts=(r>l?3:12);
            for(int it=0;it<attempts;it++){
                batch.resetTo(saved);
                if(it>0)redo++;
                initial(l,r,it);
                int target=Math.max(2,(lo-low)/(it<2?14:22));
                walk((it<2?3:9)*(hi-lo),target);
                totalLeak+=free;
                if(free+vary>(lo-low)/(it<5?5:3) || !bridges(l,r))continue;
                boolean ok=true;
                for(int j=l;j<=r;j+=child.chunksize){
                    if(!child.range(j,Math.min(r,j+child.chunksize-1))){ok=false;break;}
                }
                if(ok)return true;
            }
            failed++;batch.resetTo(saved);
            if(r>l){
                int mid=(l+r)>>>1;
                if(range(l,mid)&&range(mid+1,r))return true;
                batch.resetTo(saved);
            }
            if(failed==1)System.err.printf("%s failed level hi=%d n=%d..%d last free=%d volume=%d moving=%d%n",time(),hi,l,r,free,volume,vary);
            return false;
        }
        void log(){
            if(bottom!=null)System.err.printf("%s bottom %d calls=%d retries=%d dfs=%d vol=%d%n",time(),hi,bottom.calls,bottom.fails,bottom.cost,bottom.last);
            else{
                System.err.printf("%s level %d calls=%d retries=%d fail=%d nSpan=%d%n",time(),hi,calls,redo,failed,chunksize);
                child.log();
            }
        }
    }
    static void solveBlock(Writer out,int start,int end,int width,int floor,int stride)throws IOException{
        Level root=new Level(3*end,0,width,floor,stride);
        for(int x=1;x<=root.hi;x++)root.cut[x]=(x+2)/3;
        int nextlog=start;
        for(int n=start;n<=end;){
            int last=Math.min(end,n+root.chunksize-1);
            batch.reset(n,last);
            if(!root.range(n,last)){root.log();throw new AssertionError("stalled "+n+".."+last);}
            for(int i=n;i<=last;i++)out.write(i);
            if(last>=nextlog || last==end){
                System.err.printf("%s n=%d..%d total=%d maxDrop=%d at=%d walk=%d crossMiss=%d bottomMiss=%d%n",time(),start,last,out.total,out.peak,out.peakAt,greedySteps,badCross,badBottom);
                nextlog=last+Math.max(1000,(end-start)/10);
            }
            n=last+1;
        }
        root.log();
    }
    public static void main(String[] args)throws Exception{
        int start=Integer.parseInt(args[0]),end=Integer.parseInt(args[1]),width=Integer.parseInt(args[2]),floor=Integer.parseInt(args[3]),stride=Integer.parseInt(args[4]);
        seed=Long.parseLong(args[5]);
        if(start<2||end<start||end>400000||width<2||floor<180||stride<1||seed==0)throw new IllegalArgumentException();
        try(Writer out=new Writer(args[6],start,end)){
            for(int n=start;n<=end;){
                int upto=Math.min(end,Math.max(floor/3,n+n/2));
                solveBlock(out,n,upto,width,floor,stride);
                n=upto+1;
            }
        }
        System.err.println(time()+" done.");
    }
}
