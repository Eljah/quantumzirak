package scramble;
import java.util.*;
import static scramble.Paths.*;
import static scramble.Tests.*;
import static java.lang.Math.*;

/** Exploratory controls after looking at the pre-specified statistics. */
public final class Control {
    record Design(Circuit c,int[][] observed,int[] hits) {
        Design(Circuit c,String masks) {
            this(c,new int[c.n][c.n],new int[2]);
            for(String v:masks.split(" ")){
                long x=Long.parseLong(v,16);
                if(Long.bitCount(x)!=2)continue;
                int i=Long.numberOfTrailingZeros(x),j=Long.numberOfTrailingZeros(x&(x-1));
                observed[i][j]++;hits[c.edge[i]==j?0:1]++;
            }
        }
        double[] score(double[] polar) {
            // For each matching stratum center a*b, then also project out a+b.
            double[][] xs=new double[2][7];
            for(int i=0;i<c.n;i++)for(int j=i+1;j<c.n;j++){
                int k=(c.edge[i]==j?0:1);
                if(hits[k]==0)continue;
                double[] z=xs[k];double a=polar[i],b=polar[j],s=a*b,v=a+b;
                z[0]++;z[1]+=s;z[2]+=v;z[3]+=s*v;z[4]+=v*v;
                z[5]+=observed[i][j]*s;z[6]+=observed[i][j]*v;
            }
            double[] ans=new double[4];
            for(int k=0;k<2;k++)if(hits[k]!=0){
                double[] z=xs[k];double m=z[1]/z[0],t=z[2]/z[0];
                double slope=(z[3]-t*z[1])/(z[4]-t*z[2]);
                ans[k]=z[5]-hits[k]*m;
                ans[k+2]=ans[k]-slope*(z[6]-hits[k]*t);
            }
            return ans;
        }
    }
    static void summarize(double[] x,int[] totals){
        for(int k=0;k<4;k++)x[k]/=totals[k%2];
        x[4]=x[0]-x[1];x[5]=x[2]-x[3];
    }
    static final int R=19999;
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Map<String,String> masks=new HashMap<>();
        for(var l:read("data/masks.csv"))masks.put(l.substring(0,l.lastIndexOf(',')),l.substring(l.lastIndexOf(',')+1));
        var cs=Paths.load();int n=cs.size();check(n==1000);
        var totals=new int[2];double[][][] a=new double[n][N][4];
        double[] truth=new double[6],mu=new double[6];
        for(int i=0;i<n;i++){
            Circuit c=cs.get(i);Design rec=new Design(c,masks.get(c.prefix));
            for(int k=0;k<2;k++)totals[k]+=rec.hits[k];
            for(int j=0;j<N;j++){
                var donor=cs.get((i/N)*N+j);check(donor.n==c.n&&donor.d==c.d&&donor.series.equals(c.series));
                a[i][j]=rec.score(donor.polar);
                for(int k=0;k<4;k++)mu[k]+=a[i][j][k]/N;
            }
            for(int k=0;k<4;k++)truth[k]+=a[i][i%N][k];
        }
        check(totals[0]==667&&totals[1]==701);
        summarize(truth,totals);summarize(mu,totals);
        double[][] perm=new double[6][R];int[] ix=new int[N];
        for(int j=0;j<N;j++)ix[j]=j;
        long seed=16122029L;var rng=new SplittableRandom(seed);
        for(int r=0;r<R;r++){
            double[] v=new double[6];
            for(int i=0;i<n;i+=N){
                for(int j=N-1;j>0;j--){int t=rng.nextInt(j+1),u=ix[t];ix[t]=ix[j];ix[j]=u;}
                for(int j=0;j<N;j++){
                    double[] q=a[i+j][ix[j]];
                    for(int k=0;k<4;k++)v[k]+=q[k];
                }
            }
            summarize(v,totals);
            for(int k=0;k<6;k++)perm[k][r]=v[k];
        }
        double[] scale=new double[6];for(int k=0;k<6;k++)scale[k]=sd(perm[k]);
        int[] count=new int[6],adj=new int[6];
        for(int r=0;r<R;r++){
            double peak=0;
            for(int k=0;k<6;k++){
                double t=abs(perm[k][r]-mu[k]);
                if(t>=abs(truth[k]-mu[k])-1e-12)count[k]++;
                peak=max(peak,t/scale[k]);
            }
            for(int k=0;k<6;k++)if(peak>=abs(truth[k]-mu[k])/scale[k]-1e-12)adj[k]++;
        }
        String[] names={"edge","other","edge_residual","other_residual","difference","difference_residual"};
        try(var out=out("controls")){
            out.println("kind,observed,donor_null,mc_sd,p,max_p,draws,seed");
            for(int k=0;k<6;k++)
                out.printf("%s,%.12g,%.12g,%.12g,%.6f,%.6f,%d,%d%n",names[k],truth[k],mu[k],scale[k],
                    (count[k]+1.0)/(R+1),(adj[k]+1.0)/(R+1),R,seed);
        }
    }
}
