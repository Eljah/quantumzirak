package scramble;
import java.util.*;
import java.io.*;
import static java.lang.Math.*;
import static scramble.Paths.*;

/** Simultaneous within-cell regressions with equal cell weights and common paired permutations. */
public final class Tests {
    static final int N=50, B=19999;
    static final String[] FEATURES={"spread","mixing","cost"}, ENDPOINTS={"failure_pp","bit_error_pp"};
    static double mean(double[] a){return Arrays.stream(a).average().orElseThrow();}
    static double dot(double[] x,double[] y){
        double v=0;
        for(int i=0;i<x.length;i++)v+=x[i]*y[i];
        return v;
    }
    static double sd(double[] a){double m=mean(a),v=0;for(double z:a)v+=pow(z-m,2);return sqrt(v/(a.length-1));}
    static double cor(double[] x,double[] y){
        double mx=mean(x),my=mean(y),v=0;
        for(int i=0;i<x.length;i++)v+=(x[i]-mx)*(y[i]-my);
        return v/(x.length-1)/sd(x)/sd(y);
    }
    // Invert a positive definite Gram matrix (dimension 2 or 3).
    static double[][] inv(double[][] a){
        int p=a.length;
        double[][] b=new double[p][p];
        for(int i=0;i<p;i++)b[i][i]=1;
        for(int k=0;k<p;k++){
            double d=a[k][k];check(d>1e-8);
            for(int j=0;j<p;j++){a[k][j]/=d;b[k][j]/=d;}
            for(int i=0;i<p;i++)if(i!=k){
                double t=a[i][k];
                for(int j=0;j<p;j++){a[i][j]-=t*a[k][j];b[i][j]-=t*b[k][j];}
            }
        }
        return b;
    }
    static final class Group {
        double[][] w,y;
        double[] beta,var,hc;
        String name;
        Group(String label,List<double[]> rows,int p,PrintWriter detail){
            name=label;check(rows.size()==N);
            double[][] x=new double[p][N],g=new double[p][p];
            w=new double[p][N];y=new double[2][N];
            double[] ma=new double[N],mb=new double[N],avg=new double[p],scale=new double[p];
            beta=new double[2*p];var=beta.clone();hc=beta.clone();
            for(int i=0;i<N;i++){
                double[] r=rows.get(i);
                for(int k=0;k<p;k++)x[k][i]=r[k];
                for(int l=0;l<2;l++)y[l][i]=r[3+l];
                ma[i]=r[5];mb[i]=r[6];
            }
            for(int k=0;k<p;k++){
                avg[k]=mean(x[k]);scale[k]=sd(x[k]);check(scale[k]>0);
                for(int i=0;i<N;i++)x[k][i]=(x[k][i]-avg[k])/scale[k];
            }
            for(int k=0;k<p;k++)for(int j=0;j<p;j++)g[k][j]=dot(x[k],x[j]);
            double[][] a=inv(g);
            for(int k=0;k<p;k++)for(int i=0;i<N;i++)for(int j=0;j<p;j++)w[k][i]+=a[k][j]*x[j][i];
            for(int l=0;l<2;l++){
                double m=mean(y[l]),s=sd(y[l]);
                for(int i=0;i<N;i++)y[l][i]-=m;
                for(int k=0;k<p;k++){
                    int t=l*p+k;
                    beta[t]=dot(w[k],y[l]);var[t]=dot(w[k],w[k])*s*s;
                    detail.printf("%s,%s,%s,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g%n",
                        name,FEATURES[k],ENDPOINTS[l],avg[k],scale[k],m,s,beta[t],sqrt(var[t]),cor(ma,mb));
                }
                for(int i=0;i<N;i++){
                    double h=1.0/N,e=y[l][i];
                    for(int k=0;k<p;k++){h+=x[k][i]*w[k][i];e-=x[k][i]*beta[l*p+k];}
                    check(h<1);
                    for(int k=0;k<p;k++)hc[l*p+k]+=pow(w[k][i]*e/(1-h),2);
                }
            }
        }
        void shuffle(double[] perm,int[] ix,SplittableRandom rng){
            int p=w.length;
            for(int i=N-1;i>0;i--){int j=rng.nextInt(i+1),v=ix[i];ix[i]=ix[j];ix[j]=v;}
            for(int k=0;k<p;k++){
                double s=0,t=0;
                for(int i=0;i<N;i++){int j=ix[i];s+=w[k][i]*y[0][j];t+=w[k][i]*y[1][j];}
                perm[k]+=s;perm[p+k]+=t;
            }
        }
    }
    static void analyze(String design,List<Group> groups,PrintWriter out,int p,long seed){
        int G=groups.size(),K=p*2;
        double[] observed=new double[K],scale=new double[K],hc=new double[K],z=new double[K],perm=new double[K];
        for(var g:groups)for(int k=0;k<K;k++){observed[k]+=g.beta[k];scale[k]+=g.var[k];hc[k]+=g.hc[k];}
        for(int k=0;k<K;k++){scale[k]=sqrt(scale[k]);z[k]=abs(observed[k])/scale[k];}
        int[] counts=new int[K],maxCounts=new int[K],ix=new int[N];
        for(int i=0;i<N;i++)ix[i]=i;
        var rng=new SplittableRandom(seed);
        for(int b=0;b<B;b++){
            Arrays.fill(perm,0);
            for(var g:groups)g.shuffle(perm,ix,rng);
            double extreme=0;
            for(int k=0;k<K;k++){
                double stat=abs(perm[k])/scale[k];extreme=max(extreme,stat);
                if(stat>=z[k]-1e-12)counts[k]++;
            }
            for(int k=0;k<K;k++)if(extreme>=z[k]-1e-12)maxCounts[k]++;
        }
        for(int k=0;k<K;k++){
            double coef=observed[k]/G,u=1.96*sqrt(hc[k])/G;
            out.printf("%s,%d,%s,%s,%.12g,%.12g,%.12g,%.12g,%.12g,%.6f,%.6f,%d,%d%n",
                design,G,FEATURES[k%p],ENDPOINTS[k/p],coef,coef-u,coef+u,scale[k]/G,observed[k]/scale[k],
                (1.0+counts[k])/(B+1),(1.0+maxCounts[k])/(B+1),B,seed);
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        var cs=Paths.load();var scores=read("results/path_scores.csv");check(cs.size()==scores.size());
        var main=new TreeMap<String,List<double[]>>();
        var ref=new HashMap<Integer,double[]>();var geo=new HashMap<Integer,long[]>();var dif=new ArrayList<double[]>();
        double[][] metrics=new double[4][N];
        for(String row:read("results/exact_circuits.csv")){
            var v=row.split(",");int i=Integer.parseInt(v[0])-1;
            metrics[1][i]=Double.parseDouble(v[6]);metrics[3][i]=Double.parseDouble(v[5]);
        }
        try(var same=out("same40")){
            same.println("id,delta_spread,delta_mixing,delta_failure_pp,delta_bit_error_pp");
            for(int j=0;j<cs.size();j++){
                var c=cs.get(j);String row=scores.get(j);check(row.startsWith(c.prefix+","));
                var v=row.split(",");check(abs(c.magic-Double.parseDouble(v[14]))<1e-9);
                double[] a={Double.parseDouble(v[9]),c.magic,c.cost,100.0*c.bad/c.shots,100.0*c.errors/(c.n*c.shots),
                    Double.parseDouble(v[10]),Double.parseDouble(v[11])};
                if(c.n==16){
                    metrics[0][c.id-1]=Double.parseDouble(v[12]);metrics[2][c.id-1]=Double.parseDouble(v[13]);
                }
                if(c.extra()){
                    check(Arrays.equals(geo.get(c.id),c.partner));var r=ref.get(c.id);check(r[2]==a[2]);
                    for(int k=0;k<a.length;k++)a[k]-=r[k];
                    dif.add(a);same.printf("%d,%.12g,%.12g,%.12g,%.12g%n",c.id,a[0],a[1],a[3],a[4]);
                }else{
                    if(c.n==40&&c.d==12){ref.put(c.id,a);geo.put(c.id,c.partner);}
                    main.computeIfAbsent(c.series+","+c.n+","+c.d,k->new ArrayList<>()).add(a);
                }
            }
        }
        check(main.size()==19&&dif.size()==N);
        try(var val=out("validation");var detail=out("groups");var models=out("models")){
            val.println("quantity,walk,exact,correlation,rmse,max_difference");
            for(int i=0;i<4;i+=2){
                double[] a=metrics[i],b=metrics[i+1];double maxErr=0,sse=0;
                for(int j=0;j<N;j++){maxErr=max(maxErr,abs(a[j]-b[j]));sse+=pow(a[j]-b[j],2);}
                val.printf("%s,%.12g,%.12g,%.12g,%.12g,%.12g%n",i==0?"flips":"return",mean(a),mean(b),cor(a,b),sqrt(sse/N),maxErr);
            }
            detail.println("series,n,d,feature,outcome,x_mean,x_sd,y_mean,y_sd,beta,null_sd,split_r");
            models.println("design,groups,feature,outcome,beta,hc3_low,hc3_high,null_sd,z,p,max_p,draws,seed");
            var groups=new ArrayList<Group>();
            for(var e:main.entrySet())groups.add(new Group(e.getKey(),e.getValue(),3,detail));
            analyze("main",groups,models,3,16122026L);
            analyze("paired",List.of(new Group("paired,40,12",dif,2,detail)),models,2,16122027L);
        }
    }
}
