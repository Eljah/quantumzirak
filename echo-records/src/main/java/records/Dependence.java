package records;

import java.util.*;
import java.io.*;
import java.nio.file.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Independence diagnostics. Reuses Joint's simultaneous bounds over all pairs. */
public final class Dependence {
    static final int N=100,M=40000;
    static final double COND=log(2*N*(N-1)/.0075);
    record Range(double x,double l,double u){
        Range multiply(Range other){
            double a=l*other.l,b=l*other.u,c=u*other.l,d=u*other.u;
            return new Range(x*other.x,min(min(a,b),min(c,d)),max(max(a,b),max(c,d)));
        }
        Range subtract(Range other){return new Range(x-other.x,l-other.u,u-other.l);}
    }
    static Range sign(int count){
        double p=(double)count/M;
        return new Range(1-2*p,1-2*Nquire.upper(p,M,Joint.pairLog),1-2*Nquire.lower(p,M,Joint.pairLog));
    }
    static final Range[][] cov=new Range[N][N];
    static int[][][] counts=new int[N][N][];
    static void load()throws IOException{
        for(String row:Files.readAllLines(Path.of("data/cats_pairs.csv")).subList(1,4951)){
            int[] t=Arrays.stream(row.split(",")).mapToInt(Integer::parseInt).toArray();
            int i=t[0],j=t[1],a=t[2],b=t[3],c=t[4],d=t[5];
            counts[i][j]=new int[]{a,b,c,d};counts[j][i]=new int[]{a,c,b,d};
            cov[i][j]=cov[j][i]=sign(b+c).subtract(sign(c+d).multiply(sign(b+d)));
        }
    }
    static void conditional(int[] ix,double unanimous,double lower,PrintWriter out){
        int s=ix[0];double t0=1,t1=1,hi0=1,hi1=1,p=0;
        for(int j=1;j<ix.length;j++){
            int[] f=counts[s][ix[j]];
            int n0=f[0]+f[1],n1=f[2]+f[3];p=(double)n1/M;
            t0*=1-(double)f[1]/n0;t1*=1-(double)f[2]/n1;
            hi0*=1-Nquire.lower((double)f[1]/n0,n0,COND);
            hi1*=1-Nquire.lower((double)f[2]/n1,n1,COND);
        }
        out.printf("%d,%d,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f\n",s,ix.length-1,p,unanimous,lower,
            t0,t1,(1-p)*t0+p*t1,hi0,hi1,max(hi0,hi1));
    }
    static Range prod(int a,int b,int c,int d){return cov[a][b].multiply(cov[c][d]);}
    static void tetrads(int[] ix)throws IOException{
        Arrays.sort(ix);
        int[] winner=new int[4];double best=-Double.MAX_VALUE;int n=0,gaps=0;
        for(int a:ix)for(int b:ix)if(b>a)for(int c:ix)if(c>b)for(int d:ix)if(d>c){
            Range p=prod(a,b,c,d),q=prod(a,c,b,d),r=prod(a,d,b,c);
            double gap=max(p.l,max(q.l,r.l))-min(p.u,min(q.u,r.u));
            if(gap>best){winner=new int[]{a,b,c,d};best=gap;}
            n++;if(gap>0)gaps++;
        }
        int a=winner[0],b=winner[1],c=winner[2],d=winner[3];
        try(var w=new PrintWriter("results/joint_tetrad.csv",UTF_8)){
            w.println("quartets,separated,max_gap,a,b,c,d,product,estimate,lo,hi");
            for(int[] t:new int[][]{{a,b,c,d},{a,c,b,d},{a,d,b,c}}){
                Range x=prod(t[0],t[1],t[2],t[3]);
                w.printf("%d,%d,%.10f,%d,%d,%d,%d,%d-%d x %d-%d,%.10f,%.10f,%.10f\n",n,gaps,best,a,b,c,d,
                        t[0],t[1],t[2],t[3],x.x,x.l,x.u);
            }
        }
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);load();
        int[] largest=new int[0];
        try(var out=new PrintWriter("results/joint_conditional.csv",UTF_8)){
            out.println("seed,copies,ones,agreement,agreement_lo,product0,product1,weighted_product,product0_hi,product1_hi,independent_hi");
            var input=Files.readAllLines(Path.of("results/joint_pairs.csv"));
            for(String s:input.subList(1,input.size())){
                String[] z=s.split(",");
                int[] ix=Arrays.stream(z[7].split(" ")).mapToInt(Integer::parseInt).toArray();
                if(ix.length<2)continue;
                conditional(ix,Double.parseDouble(z[4]),Double.parseDouble(z[5]),out);
                if(ix.length>largest.length)largest=ix;
            }
        }
        tetrads(largest);
    }
}
