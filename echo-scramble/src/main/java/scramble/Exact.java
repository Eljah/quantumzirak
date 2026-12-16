package scramble;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import java.util.zip.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.*;

/** Dense replay of 16-qubit mirrors, and a diagnostic incoherent Pauli walk.
 * The intervention is simulated. The archive contains unperturbed observations only. */
public final class Exact {
    static final int N=16,D=1<<N,SAMPLES=8192;
    static final long SEED=101608192L;
    static void check(boolean b){if(!b)throw new IllegalArgumentException("Invalid H2 simulation or input");}
    static String[] fields(BufferedReader in)throws IOException{return in.readLine().split(" ");}
    static int at(String[] f,int j){return Integer.parseInt(f[j]);}
    static double rad(String v){return PI*Double.parseDouble(v);}
    static final class State{
        final double[] r=new double[D],im=new double[D];
        void local(int q,double c,double s,double t){
            int m=1<<q;
            double[] a=r,b=im;
            for(int h=0;h<D;h+=2*m){
                for(int j=h;j<h+m;j++){
                    int k=j+m;
                    double u=a[j],v=b[j],w=a[k],z=b[k];
                    a[j]=c*u-s*w+t*z;b[j]=c*v-s*z-t*w;
                    a[k]=c*w+s*u+t*v;b[k]=c*z+s*v-t*u;
                }
            }
        }
        void z(int q,double theta){
            int m=1<<q;
            double c=cos(theta),s=sin(theta);
            for(int h=m;h<D;h+=2*m)for(int j=h;j<h+m;j++){
                double a=r[j],b=im[j];
                r[j]=c*a-s*b;im[j]=s*a+c*b;
            }
        }
        void phase(byte[] p){
            double[] a=r,b=im,cs={1,0,-1,0},sn={0,1,0,-1};
            for(int u=0;u<D;u++){
                int k=p[u];double x=a[u],y=b[u];a[u]=x*cs[k]-y*sn[k];b[u]=y*cs[k]+x*sn[k];
            }
        }
        // Y is represented by XZ, equivalent up to global phase.
        void from(State mid,int q,int axis){
            int m=1<<q;
            for(int j=0;j<D;j++){
                int k=axis==3||axis==0?j:j^m;
                double f=axis>=2&&(j&m)!=0?-1:1;
                r[k]=f*mid.r[j];im[k]=f*mid.im[j];
            }
        }
        double prob(int i){return r[i]*r[i]+im[i]*im[i];}
        double[] bloch(int q){
            int m=1<<q;double x=0,y=0,z=0;
            for(int h=0;h<D;h+=2*m)for(int j=h;j<h+m;j++){
                int k=j+m;
                x+=r[j]*r[k]+im[j]*im[k];
                y+=r[j]*im[k]-im[j]*r[k];
                z+=prob(j)-prob(k);
            }
            return new double[]{1,2*x,2*y,z};
        }
    }
    static final class Layer {
        final double[] c=new double[N],s=new double[N],t=new double[N],angle=new double[N];
        final double[] toX=new double[4*N],toXY=new double[4*N];
        final int[] pair=new int[N];
        final byte[] phase;
        final boolean terminal;
        Layer(BufferedReader in,boolean last)throws IOException{
            terminal=last;
            for(int q=0;q<N;q++){
                String[] row=fields(in);check(row[0].equals("U")&&at(row,1)==q);
                double th=rad(row[2]),ph=rad(row[3]),a=cos(ph),b=sin(ph);
                c[q]=cos(th*.5);s[q]=sin(th*.5)*b;t[q]=sin(th*.5)*a;
                // SO(3) adjoint action, columns indexed X,Y,Z. Only the first two rows needed.
                double l=cos(th),h=sin(th),d=1-l;
                double[] xx={0,l+d*a*a,d*a*b,h*b},yy={0,d*a*b,l+d*b*b,-h*a};
                for(int j=1;j<=3;j++){
                    int k=4*q+j;
                    toX[k]=xx[j]*xx[j];toXY[k]=toX[k]+yy[j]*yy[j];
                    check(toXY[k]<=1+1e-12);
                }
            }
            if(last){
                for(int q=0;q<N;q++){
                    String[] row=fields(in);check(row[0].equals("Z")&&at(row,1)==q);
                    angle[q]=rad(row[2]);
                }
                phase=null;
            }else{
                int seen=0;
                for(int j=0;j<N;j+=2){
                    String[] row=fields(in);check(row[0].equals("ZZ"));
                    int a=pair[j]=at(row,1),b=pair[j+1]=at(row,2);
                    check(a>=0&&a<N&&b>=0&&b<N);seen|=(1<<a)|(1<<b);
                }
                check(seen==D-1);
                phase=new byte[D];
                for(int j=0;j<D;j++){
                    int k=0;for(int p=0;p<N;p+=2)k+=((j>>pair[p])^(j>>pair[p+1]))&1;
                    phase[j]=(byte)(k&3);
                }
            }
        }
        void apply(State x,boolean output){
            for(int j=0;j<N;j++)x.local(j,c[j],s[j],t[j]);
            if(!terminal)x.phase(phase);
            else if(!output)for(int q=0;q<N;q++)x.z(q,angle[q]);
        }
        void walk(int[] x,SplittableRandom rng){
            for(int i=0;i<N;i++)if(x[i]!=0){
                int k=4*i+x[i];double u=rng.nextDouble();
                x[i]=u<toX[k]?1:u<toXY[k]?2:3;
            }
            if(!terminal)for(int j=0;j<N;j+=2){
                int a=pair[j],b=pair[j+1];
                if(odd(x[a])^odd(x[b])){x[a]^=3;x[b]^=3;}
            }
        }
        static boolean odd(int x){return x==1||x==2;}
    }
    static final class Circuit{
        final int id,target;
        final int[] masks=new int[20];
        final Layer[] front=new Layer[7],back=new Layer[7];
        Circuit(BufferedReader in,int n)throws IOException{
            var x=fields(in);id=at(x,0);target=at(x,1);
            check(id==n&&x.length==22);
            for(int j=0;j<20;j++) masks[j]=Integer.parseInt(x[2+j],16);
            for(Layer[] a:List.of(front,back))for(int l=0;l<7;l++)a[l]=new Layer(in,l==6);
        }
        double[] walk(int q,int p){
            var rng=new SplittableRandom(SEED+id*100+q*3+p);
            int[] x=new int[N];
            long ret=0,w=0,w2=0;
            for(int i=0;i<SAMPLES;i++){
                Arrays.fill(x,0);x[q]=p;
                for(var l:back)l.walk(x,rng);
                int k=0;for(int v:x)if(Layer.odd(v))k++;
                if(k==0)ret++;
                w+=k;w2+=k*k;
            }
            double mean=(double)w/SAMPLES,pr=(double)ret/SAMPLES;
            return new double[]{pr,mean,pr*(1-pr)/(SAMPLES-1),((double)w2/SAMPLES-mean*mean)/(SAMPLES-1)};
        }
        Trial run(){
            Trial t=new Trial();
            var mid=new State();mid.r[0]=1;
            for(int l=0;l<7;l++){
                front[l].apply(mid,false);
                for(int q=0;q<N;q++){
                    var a=mid.bloch(q);
                    t.purity[l][q]=(1+a[1]*a[1]+a[2]*a[2]+a[3]*a[3])/2;
                }
            }
            var tmp=new State();
            for(int index=-1;index<48;index++){
                int q=max(0,index/3),p=index<0?0:index%3+1;
                tmp.from(mid,q,p);
                for(var layer:back)layer.apply(tmp,true);
                double ret=tmp.prob(target),w=0,sum=0;
                for(int i=0;i<D;i++){
                    double v=tmp.prob(i);int k=Integer.bitCount(i^target);
                    sum+=v;w+=k*v;
                    if(index>=0)t.weights[k]+=v/48;
                }
                check(abs(sum-1)<2e-10);
                if(index<0){check(abs(ret-1)<1e-10);t.base=ret;continue;}
                double m=mid.bloch(q)[p];
                t.maxErr=max(t.maxErr,abs(m*m-ret));
                check(abs(m*m-ret)<1e-10);
                double[] n=walk(q,p);
                t.rows[index]=new double[]{ret,w,n[0],n[1],sqrt(n[2]),sqrt(n[3])};
                t.ret+=ret/48;t.w+=w/48;t.mcr+=n[0]/48;t.mcw+=n[1]/48;
                t.vr+=n[2]/(48*48);t.vw+=n[3]/(48*48);
            }
            for(int v:masks){if(v==0)t.realRet+=.05;t.realW+=Integer.bitCount(v)*.05;t.obs[Integer.bitCount(v)]++;}
            return t;
        }
    }
    static class Trial{
        double[][] purity=new double[7][N],rows=new double[48][];
        double[] weights=new double[N+1];
        int[] obs=new int[N+1];
        double base,ret,w,mcr,mcw,vr,vw,maxErr,realRet,realW;
        double mean(int layer){return Arrays.stream(purity[layer]).average().orElseThrow();}
        double avg(){double sum=0;for(int i=0;i<6;i++)sum+=mean(i);return sum/6;}
    }
    static PrintWriter out(String name,String header)throws IOException{
        PrintWriter p=new PrintWriter("results/exact_"+name+".csv",UTF_8);
        p.println(header);return p;
    }
    static void write(Trial[] trials)throws IOException{
        try(var o=out("circuits","circuit,ideal_return,max_bloch_error,purity6,purity_mean1_6,exact_return,exact_weight,walk_return,walk_weight,walk_return_se,walk_weight_se,shots,observed_return,observed_weight");
            var a=out("faults","circuit,qubit,axis,exact_return,exact_weight,walk_return,walk_weight,walk_return_se,walk_weight_se");
            var e=out("purity","circuit,layer,mean_purity,minimum,maximum,mean_pauli_return");
            var w=out("weights","circuit,wrong_bits,exact_probability,observed_count")){
            int id=0;
            for(Trial t:trials){
                id++;
                o.printf("%d,%.14f,%.5g,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,20,%.7f,%.7f\n",id,t.base,t.maxErr,t.mean(5),t.avg(),t.ret,t.w,t.mcr,t.mcw,sqrt(t.vr),sqrt(t.vw),t.realRet,t.realW);
                for(int j=0;j<48;j++){
                    a.printf("%d,%d,%c",id,j/3,"XYZ".charAt(j%3));
                    for(double v:t.rows[j])a.printf(",%.12f",v);
                    a.println();
                }
                for(int l=0;l<6;l++){
                    var st=Arrays.stream(t.purity[l]).summaryStatistics();
                    e.printf("%d,%d,%.12f,%.12f,%.12f,%.12f\n",id,l+1,st.getAverage(),st.getMin(),st.getMax(),(2*st.getAverage()-1)/3);
                }
                for(int k=0;k<=N;k++)w.printf("%d,%d,%.12f,%d\n",id,k,t.weights[k],t.obs[k]);
            }
        }
    }
    static void standardize(double[] a){
        double u=Arrays.stream(a).average().orElseThrow(),s=0;
        for(int i=0;i<a.length;i++){a[i]-=u;s+=a[i]*a[i];}
        for(int i=0;i<a.length;i++)a[i]/=sqrt(s);
    }
    static void tests(Trial[] trials)throws IOException{
        // Arbitrary failure rates per circuit disappear when conditioning on nonzero counts.
        int sumSquares=0;
        for(Trial t:trials){
            int count=20-t.obs[0];
            sumSquares+=count*count;
        }
        try(var clusters=out("clusters","k,sum_n_squared,p_upper_family,min_other_lower95");
            var o=out("tails","k,errors,observed,expected,p_double,p_family,min_other_lower95")){
            for(int k=1;k<N;k++){
                double[] dp=new double[20*trials.length+1];dp[0]=1;
                int n=0,obs=0;double expected=0;
                for(Trial t:trials){
                    double q=0;
                    for(int j=1;j<=k;j++){obs+=t.obs[j];q+=t.weights[j];}
                    q/=1-t.ret;check(q>0&&q<1);
                    for(int m=t.obs[0];m<20;m++){
                        expected+=q;
                        for(int h=++n;h>=1;h--)dp[h]=dp[h]*(1-q)+dp[h-1]*q;
                        dp[0]*=1-q;
                    }
                }
                double hi=0,lo=0;
                for(int h=obs;h<=n;h++)hi+=dp[h];
                for(int h=0;h<=obs;h++)lo+=dp[h];
                double p=min(1,2*min(hi,lo));
                double lower=max(0,(obs-expected-sqrt(n*.5*log(15/.05)))/n);
                // Independent circuits, with arbitrary dependence inside each circuit,
                // assuming the same means conditional on the counts of failed shots.
                double excess=max(0,obs-expected);
                double upper=min(1,15*exp(-2*excess*excess/sumSquares));
                double lowerCluster=max(0,(obs-expected-sqrt(sumSquares*.5*log(15/.05)))/n);
                clusters.printf("%d,%d,%.10g,%.9f\n",k,sumSquares,upper,lowerCluster);
                o.printf("%d,%d,%d,%.12f,%.10g,%.10g,%.9f\n",k,n,obs,expected,p,min(1,15*p),lower);
            }
        }
        // The same relabelling of circuits is used for both observed responses.
        int n=trials.length,B=99999;
        String[] names={"purity_mean1_6","exact_return","exact_weight","observed_return","observed_weight"};
        double[][] z=new double[5][n];
        int[] order=new int[n],ge=new int[6],maxge=new int[6];
        double[] stat=new double[6],orig=new double[6];
        for(int i=0;i<n;i++){
            Trial t=trials[i];order[i]=i;
            z[0][i]=t.avg();z[1][i]=t.ret;z[2][i]=t.w;z[3][i]=t.realRet;z[4][i]=t.realW;
        }
        for(double[] v:z)standardize(v);
        var rand=new SplittableRandom(102016);
        for(int b=0;b<=B;b++){
            if(b>0)for(int i=n-1;i>0;i--){
                int j=rand.nextInt(i+1),u=order[j];order[j]=order[i];order[i]=u;
            }
            double top=0;
            for(int j=0;j<6;j++){
                double s=0;
                for(int i=0;i<n;i++)s+=z[j/2][i]*z[3+j%2][order[i]];
                if(b==0)orig[j]=s;
                stat[j]=abs(s);top=max(top,stat[j]);
            }
            for(int j=0;j<6;j++){
                if(stat[j]>=abs(orig[j])-1e-13)ge[j]++;
                if(top>=abs(orig[j])-1e-13)maxge[j]++;
            }
        }
        try(var o=out("comparison","predictor,target,pearson,p_single,p_max6")){
            for(int j=0;j<6;j++)o.printf("%s,%s,%.12f,%.5f,%.5f\n",names[j/2],names[3+j%2],orig[j],ge[j]/(B+1.),maxge[j]/(B+1.));
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        int n=50;
        ExecutorService pool=Executors.newFixedThreadPool(Integer.getInteger("scramble.exact.threads",4));
        List<Future<Trial>> jobs=new ArrayList<>();
        try(var in=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(Path.of("data/exact_circuits.txt.gz"))),US_ASCII))){
            for(int j=1;j<=n;j++){Circuit c=new Circuit(in,j);jobs.add(pool.submit(c::run));}
            if(n==50)check(in.readLine()==null);
        }finally{pool.shutdown();}
        Trial[] trials=new Trial[n];
        for(int i=0;i<n;i++)trials[i]=jobs.get(i).get();
        write(trials);tests(trials);
    }
}
