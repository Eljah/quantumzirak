package learn;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Location-only certificates of the conserved charge. No circuit or outcome sampling. */
public final class Crossing {
    static final int N=10_000, GRID=10_000;
    static final double Z=1.959963984540054;
    static final int[] SIZES={6,10,14,18,32,64,128};
    static final long SEED=2026121613L;
    static final Path OUT=Path.of("results");

    // Negative component size at a root. Path halving on all other nodes.
    static final class DSU {
        final int[] a;
        DSU(int n){a=new int[n]; reset();}
        void reset(){Arrays.fill(a,-1);}
        int root(int x){
            while(a[x]>=0){
                if(a[a[x]]>=0)a[x]=a[a[x]];
                x=a[x];
            }
            return x;
        }
        void join(int x,int y){
            x=root(x); y=root(y);
            if(x==y)return;
            if(a[x]>a[y]){int t=x;x=y;y=t;}
            a[x]+=a[y];a[y]=x;
        }
    }
    static final class Circuit {
        final int l,m;
        final int[] left,right,rank,dist,next,head=new int[GRID+1];
        final DSU dsu;
        Circuit(int l){
            this.l=l; m=l*(l-1);
            left=new int[m];right=new int[m];rank=new int[m];next=new int[m];
            // Vertices are cumulative charges between adjacent wires.
            int[] h=new int[l+1];h[l]=1;
            int n=2;
            for(int t=0;t<l-1;t++){
                for(int j=1;j<l;j++) if(t==0||((j+t)&1)==1)h[j]=n++;
                for(int j=0;j<l;j++){
                    left[t*l+j]=h[j];right[t*l+j]=h[j+1];
                }
            }
            dsu=new DSU(n);
            dist=new int[n];
        }
        int signed(){
            // Add readings in non-decreasing order of activation probability.
            Arrays.fill(head,-1);
            for(int e=0;e<m;e++){
                int b=rank[e]; next[e]=head[b]; head[b]=e;
            }
            dsu.reset();
            for(int b=1;b<=GRID;b++) if(head[b]>=0){
                for(int e=head[b];e>=0;e=next[e]) dsu.join(left[e],right[e]);
                if(dsu.root(0)==dsu.root(1))return b;
            }
            throw new IllegalStateException();
        }
        int forward(){
            // Minimise the largest rank along paths that only go to the right.
            Arrays.fill(dist,GRID+1);dist[0]=0;
            for(int j=0;j<l;j++)for(int e=j;e<m;e+=l){
                int v=right[e];
                dist[v]=Math.min(dist[v],Math.max(dist[left[e]],rank[e]));
            }
            return dist[1];
        }
        int layer(){
            int a=GRID;
            for(int t=0;t<l-1;t++){
                int mx=0;
                for(int j=0;j<l;j++)mx=Math.max(mx,rank[t*l+j]);
                a=Math.min(a,mx);
            }
            return a;
        }
        // Complementary network of unitary gates. A missing measurement
        // is an undirected wire between two neighbouring layers.
        boolean blocked(int p){
            DSU wires=new DSU(l*l);
            for(int t=0;t<l;t++){
                for(int j=t%2;j+1<l;j+=2) wires.join(t*l+j,t*l+j+1);
                if(t==0||t==l-1)for(int j=1;j<l;j++)wires.join(t*l,t*l+j);
            }
            for(int e=0;e<m;e++)if(rank[e]>p)wires.join(e,e+l);
            return wires.root(0)!=wires.root(m);
        }
        int[] thresholds(boolean check){
            int s=signed(),f=forward(),b=layer();
            if(!(s<=f && f<=b))throw new AssertionError("ordering");
            if(check&&(blocked(s-1)||!blocked(s)))throw new AssertionError("planar dual");
            return new int[]{s,f,b};
        }
    }

    static void small(PrintWriter out){
        out.println("L,readings,masks,signed,forward,layer");
        for(int l:new int[]{2,4}){
            Circuit c=new Circuit(l);int[][] cnt=new int[c.m+1][4];
            for(int mask=0;mask<1<<c.m;mask++){
                for(int e=0;e<c.m;e++)c.rank[e]=((mask>>>e)&1)!=0?1:2;
                int[] k=c.thresholds(true),a=cnt[Integer.bitCount(mask)];
                a[0]++;
                for(int j=0;j<3;j++)if(k[j]==1)a[j+1]++;
            }
            for(int k=0;k<=c.m;k++){
                int[] a=cnt[k];
                out.printf(Locale.ROOT,"%d,%d,%d,%d,%d,%d%n",l,k,a[0],a[1],a[2],a[3]);
            }
        }
    }
    static double wilson(int k,int sign){
        double r=(double)k/N,d=Z*Z/N;
        if(sign<0&&k==0)return 0;
        if(sign>0&&k==N)return 1;
        return (r+d/2+sign*Z*Math.sqrt((r*(1-r)+d/4)/N))/(1+d);
    }
    static double quantile(int[] cdf,double q,int sign){
        // A conservative outward rounding of the two score-test ranks.
        double raw=N*q+sign*Z*Math.sqrt(N*q*(1-q));
        int target=(int)(sign<0?Math.floor(raw):Math.ceil(raw));
        for(int b=1;b<=GRID;b++)if(cdf[b]>=target)return b/(double)GRID;
        throw new IllegalStateException();
    }
    static void sample(int l,PrintWriter grid,PrintWriter quant){
        Circuit c=new Circuit(l);
        SplittableRandom random=new SplittableRandom(SEED+l);
        int[][] cdf=new int[3][GRID+1];
        for(int i=0;i<N;i++){
            for(int e=0;e<c.m;e++) c.rank[e]=1+random.nextInt(GRID);
            int[] b=c.thresholds(i<10);
            for(int j=0;j<3;j++)cdf[j][b[j]]++;
        }
        for(int[] row:cdf)for(int b=1;b<=GRID;b++)row[b]+=row[b-1];
        for(int percent=0;percent<=100;percent++){
            if(percent%5!=0 && (percent<40 || percent>70))continue;
            int b=percent*(GRID/100);
            double p=percent/100.;
            double theory=-StrictMath.expm1((l-1)*StrictMath.log1p(-StrictMath.pow(p,l)));
            grid.printf(Locale.ROOT,"%d,%.2f,%d",l,p,N);
            for(var v:cdf){
                int x=v[b];
                grid.printf(Locale.ROOT,",%d,%.7f,%.7f,%.7f",x,x/(double)N,wilson(x,-1),wilson(x,1));
            }
            grid.printf(Locale.ROOT,",%.12g%n",theory);
        }
        String[] names={"signed","forward","layer"};
        for(int j=0;j<3;j++)for(double q:new double[]{.1,.5,.9}){
            quant.printf(Locale.ROOT,"%d,%s,%d,%.1f",l,names[j],N,q);
            for(int s:new int[]{0,-1,1})quant.printf(Locale.ROOT,",%.4f",quantile(cdf[j],q,s));
            quant.printf(Locale.ROOT,",%.8f%n",StrictMath.pow(-StrictMath.expm1(StrictMath.log1p(-q)/(l-1)),1./l));
        }
    }
    public static void run() throws IOException {
        Files.createDirectories(OUT);
        try(var grid=new PrintWriter(Files.newBufferedWriter(OUT.resolve("crossing_grid.csv")));
            var quant=new PrintWriter(Files.newBufferedWriter(OUT.resolve("crossing_quantiles.csv")));
            var checks=new PrintWriter(Files.newBufferedWriter(OUT.resolve("crossing_exact.csv")))){
            small(checks);
            grid.println("L,p,n,signed_n,signed,signed_lo,signed_hi,forward_n,forward,forward_lo,forward_hi,layer_n,layer,layer_lo,layer_hi,layer_theory");
            quant.println("L,rule,n,quantile,p,p_lo,p_hi,layer_theory_p");
            for(int l:SIZES)sample(l,grid,quant);
            if(grid.checkError()||quant.checkError()||checks.checkError())throw new IOException();
        }
    }
    public static void main(String[] args)throws IOException {run();}
}
