package sky;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Secondary test of a phenomenological quartic response of the Sanner et al. clocks. */
public final class Cubic {
    static final double DAY=86164.0905/3600,CHI=9.487729036781154;
    static final int K=18,H=14,B=9999;
    record Point(double t,double y){}
    static List<String[]> read(String name)throws IOException{
        return Files.readAllLines(Path.of("data/optical_"+name+".csv")).stream().skip(1).map(s->s.split(",")).toList();
    }
    record Axis(double p,double q){
        double value(String x){return (Double.parseDouble(x)-p)/q;}
    }
    static Axis axis(String key)throws IOException{
        double x=0,y=0,xx=0,xy=0,n=0;
        for(String[] r:read("ticks"))if(r[0].equals(key)){
            double a=Double.parseDouble(r[1]),b=Double.parseDouble(r[2]);
            x+=a;y+=b;xx+=a*a;xy+=a*b;n++;
        }
        double q=(xy-x*y/n)/(xx-x*x/n);return new Axis((y-q*x)/n,q);
    }
    static double[] row(double t){
        double[] v=new double[K];v[0]=1;v[1]=t/5000;
        for(int h=0;h<8;h++){
            double phase=2*PI*t*(1+h%4)/(h<4?24:DAY);
            v[2+2*h]=cos(phase);v[3+2*h]=sin(phase);
        }
        return v;
    }
    static double[][] inverse(double[][] m,int n){
        double[][] a=new double[n][2*n],r=new double[m.length][m.length];
        for(int i=0;i<n;i++){System.arraycopy(m[i],0,a[i],0,n);a[i][i+n]=1;}
        for(int i=0;i<n;i++){
            int k=i;for(int j=i+1;j<n;j++)if(abs(a[j][i])>abs(a[k][i]))k=j;
            double[] w=a[k];a[k]=a[i];a[i]=w;
            double p=w[i];if(abs(p)<1e-12)throw new IllegalStateException("rank");
            for(int j=i;j<2*n;j++)w[j]/=p;
            for(int j=0;j<n;j++)if(i!=j){
                double s=a[j][i];for(int l=i;l<2*n;l++)a[j][l]-=s*w[l];
            }
        }
        for(int i=0;i<n;i++)System.arraycopy(a[i],n,r[i],0,n);return r;
    }
    static double dot(double[] a,double[] b){
        double t=0;for(int i=0;i<a.length;i++)t+=a[i]*b[i];return t;
    }
    static double[] mul(double[][] a,double[] v){
        double[] r=new double[a.length];for(int i=0;i<a.length;i++)r[i]=dot(a[i],v);return r;
    }
    static class Block{
        double[][] g=new double[K][K],p=new double[4][K];
        double[] xy=new double[K],u;
        void add(double[] v,double y){
            for(int j=0;j<K;j++){
                xy[j]+=v[j]*y;
                for(int k=0;k<K;k++)g[j][k]+=v[j]*v[k];
            }
        }
        void prepare(double[][] inv,double[] b0){
            double[] h=xy.clone();for(int j=0;j<K;j++)h[j]-=dot(g[j],b0);
            u=mul(inv,h);
            for(int j=0;j<4;j++)for(int k=0;k<K;k++)p[j][k]=dot(inv[H+j],g[k]);
        }
    }
    static double[][] sandwich(List<Block> blocks,double[] beta,int[] signs,int n){
        double[][] v=new double[4][4];double[] s=new double[4];int G=blocks.size();
        for(int g=0;g<G;g++){
            Block b=blocks.get(g);
            for(int i=0;i<4;i++)s[i]=(signs==null?1:signs[g])*b.u[H+i]-dot(b.p[i],beta);
            for(int i=0;i<4;i++)for(int j=0;j<4;j++)v[i][j]+=s[i]*s[j];
        }
        for(double[] r:v)for(int j=0;j<4;j++)r[j]*=(G/(G-1.))*((n-1.)/(n-K));
        return v;
    }
    static double wald(double[] v,double[][] m){
        double[] w=Arrays.copyOfRange(v,H,K);return dot(w,mul(inverse(m,4),w));
    }
    // Jacobi rotations and Gershgorin upper bound for the largest covariance eigenvalue.
    static double eig(double[][] m){
        double[][] a=new double[4][4];
        for(int i=0;i<4;i++)a[i]=m[i].clone();
        for(int it=0;it<50;it++){
            int p=0,q=1;
            for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(abs(a[p][q])<abs(a[i][j])){p=i;q=j;}
            if(abs(a[p][q])<1e-13)break;
            double t=.5*atan2(2*a[p][q],a[q][q]-a[p][p]),c=cos(t),s=sin(t);
            double u=a[p][p],v=a[q][q],w=a[p][q];
            a[p][p]=c*c*u-2*c*s*w+s*s*v;
            a[q][q]=s*s*u+2*c*s*w+c*c*v;
            a[q][p]=a[p][q]=0;
            for(int j=0;j<4;j++)if(j!=p&&j!=q){
                double x=a[p][j],y=a[q][j];
                a[j][p]=a[p][j]=c*x-s*y;a[j][q]=a[q][j]=s*x+c*y;
            }
        }
        double r=0;for(double[] row:a){double z=0;for(double x:row)z+=abs(x);r=max(r,z);}
        return r;
    }
    static double norm2(double f,double g,double angle){return f*f+g*g-2*f*g*cos(angle);}
    static double sinc(double x){return x==0?1:sin(x)/x;}
    record Shape(double a,double b){
        double gain(double s,double p){return sqrt(a*(s-4*s*s+27*p)+b*(4-8*s+4*s*s-48*p));}
        double low(){return gain(1./3,1./27);}
        double high(){return gain(0,0);}
    }
    static Shape shape(double hours){
        double x=toRadians(108.5),y=toRadians(74.2),d=toRadians(71.1);
        double a=norm2(pow(sin(x),3)*cos(x),pow(sin(y),3)*cos(y),3*d)*pow(sinc(3*PI*hours/DAY),2);
        double b=norm2(pow(sin(x),4),pow(sin(y),4),4*d)*pow(sinc(4*PI*hours/DAY),2)/64;
        if(!(a<8*b && b<a && 27*a<48*b))throw new IllegalStateException("monotonicity");
        return new Shape(a,b);
    }
    static void test(List<Point> pts,int width,int offset,PrintWriter fit,PrintWriter tests,PrintWriter cov){
        var total=new Block();var byTime=new TreeMap<Integer,Block>();
        for(Point p:pts){
            var x=row(p.t);
            total.add(x,p.y);byTime.computeIfAbsent((int)floor((p.t+offset)/width),k->new Block()).add(x,p.y);
        }
        var blocks=new ArrayList<>(byTime.values());
        var inv=inverse(total.g,K);
        var b=mul(inv,total.xy);
        var b0=mul(inverse(total.g,H),total.xy);
        for(Block g:blocks)g.prepare(inv,b0);
        var trial=b.clone();for(int j=0;j<K;j++)trial[j]-=b0[j];
        var V=sandwich(blocks,trial,null,pts.size());double W=wald(b,V);
        int[] s=new int[blocks.size()];int count=0;long seed=160404L;
        for(int r=0;r<B;r++){
            Arrays.fill(trial,0);
            for(int i=0;i<s.length;i++){
                long v=(seed+=0x9e3779b97f4a7c15L);
                v=(v^(v>>>30))*0xbf58476d1ce4e5b9L;
                v=(v^(v>>>27))*0x94d049bb133111ebL;
                int sign=s[i]=(v^(v>>>31))<0?-1:1;
                var u=blocks.get(i).u;
                for(int j=0;j<K;j++)trial[j]+=sign*u[j];
            }
            if(wald(trial,sandwich(blocks,trial,s,pts.size()))>=W)count++;
        }
        double length=0;
        for(int j=0;j<4;j++){
            length+=b[H+j]*b[H+j];
            cov.printf("%d,%d,%d,%.11f,%.11f,%.11f,%.11f%n",width,offset,j,V[j][0],V[j][1],V[j][2],V[j][3]);
        }
        length=sqrt(length);
        double radius=sqrt(CHI*eig(V)),upper=length+radius;
        tests.printf("%d,%d,%d,%d,%.10f,%d,%d,%.6f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",width,offset,pts.size(),blocks.size(),W,count,B,
            (1.+count)/(1.+B),length,radius,upper,upper/shape(0).low(),upper/shape(.5).low(),upper/shape(0).low()/.642121,upper/shape(1).low());
        for(int i=0;i<4;i+=2)fit.printf("%d,%d,%d,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f%n",width,offset,3+i/2,
            b[H+i],b[H+i+1],sqrt(V[i][i]),sqrt(V[i+1][i+1]),hypot(b[H+i],b[H+i+1]),hypot(b[H+i],b[H+i+1])/.642121);
    }
    static PrintWriter out(String name,String header)throws IOException{
        var p=new PrintWriter("results/cubic_"+name+".csv","UTF-8");p.println(header);return p;
    }
    public static void run()throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        Axis h=axis("h"),f=axis("mHz");List<Point> pts=new ArrayList<>();
        for(var r:read("bins"))pts.add(new Point(h.value(r[1]),f.value(r[2])));
        if(pts.size()!=2426)throw new IOException("point count");
        try(var fit=out("fit","hours,shift,harmonic,cos_mHz,sin_mHz,se_cos,se_sin,amplitude_mHz,fractional_1e18");
            var stats=out("test","hours,shift,n,clusters,W,exceed,B,p,norm_mHz,radius95_mHz,upper95_mHz,g95_mHz,g95_box30_mHz,g95_fractional_1e18,g95_box60_mHz");
            var cov=out("cov","hours,shift,index,C3,S3,C4,S4");
            var directions=out("gain","averaging_h,A,B,gain_111,gain_110,gain_100")){
            for(int w:new int[]{24,72})for(int offset=0;offset<w;offset+=12)test(pts,w,offset,fit,stats,cov);
            for(double a:new double[]{0,.5,1}){
                Shape m=shape(a);
                directions.printf("%.1f,%.13f,%.13f,%.13f,%.13f,%.13f%n",a,m.a,m.b,m.low(),m.gain(.25,0),m.high());
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
