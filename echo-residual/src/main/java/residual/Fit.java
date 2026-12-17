package residual;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Voltage moments after centering each duration at its training means. */
final class Fit {
    static final int P=64, N=66;
    static final List<String> SEARCH=List.of("0.0014","0.0103","0.0171");
    static final double[] GRID=java.util.stream.IntStream.rangeClosed(120,460)
        .filter(k->k%2==0||k==125).mapToDouble(k->k/40.).toArray();
    record Block(int time,int n,double[][] m){}
    record Axis(String label, Block train, List<Block> main, List<Block> odd) {
        List<Block> tests(boolean isOdd){return isOdd?odd:main;}
    }
    record Mode(String file,double rabi,List<Axis> axes){}
    static Block read(DataInputStream d,int t,int n,double scale)throws IOException {
        if(d.readInt()!=n)throw new IOException("bad block count");
        var m=new double[N][N];
        for(int i=0;i<N;i++)for(int j=i;j<N;j++)m[j][i]=m[i][j]=d.readInt()*scale/1e5;
        return new Block(t,n,m);
    }
    static List<Mode> data()throws IOException {
        var modes=new ArrayList<Mode>();
        var rows=Files.readAllLines(Path.of("data/groups.csv"));
        var freq=Files.readAllLines(Path.of("results/rabi.csv"));
        int k=1;
        for(String file:Rabi.FILES){
            String[] fit=freq.get(modes.size()+1).split(",");
            if(!fit[0].equals(file))throw new IOException(file);
            var axes=new ArrayList<Axis>();
            int dt=(file.equals("0.0103")||file.equals("0.0171"))?100:200;
            try(var d=new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of("data/"+file+".bin"))))){
                if(d.readInt()!=0x52323541)throw new IOException("wrong input version");
                for(String axis:List.of("X","Y","Z")){
                    var main=new ArrayList<Block>();var odd=new ArrayList<Block>();
                    int nt=0;
                    for(int j=0;j<31;j++){
                        var r=rows.get(k++).split(",");
                        int time=2000+j*dt;
                        boolean extra=time%200>0;
                        if(!r[0].equals(file)||!r[1].equals(axis)||Integer.parseInt(r[2])!=time||
                            !r[3].equals(extra?"odd":"main"))throw new IOException("bad group");
                        if(!extra)nt+=Integer.parseInt(r[5]);
                        (extra?odd:main).add(read(d,time,Integer.parseInt(r[6]),1));
                    }
                    axes.add(new Axis(axis,read(d,0,nt,64),main,odd));
                }
                if(d.read()!=-1)throw new IOException("extra data");
            }
            modes.add(new Mode(file,Double.parseDouble(fit[1]),axes));
        }
        if(k!=rows.size())throw new IOException("extra metadata");
        return modes;
    }
    static double dot(double[] x,double[] y) {
        double z=0;
        for(int j=0;j<x.length;j++)z+=x[j]*y[j];
        return z;
    }
    static double[][] basis(double rabi,double extra,int order) {
        // The time origin and scale of the linear factors do not change their span.
        int cols=3*(order+1)+(extra>0?2:0);
        double[][] u=new double[cols][32];
        for(int i=0;i<32;i++){
            double t=.04*i,a=2*PI*rabi*t,p=1;
            for(int j=0;j<=order;j++){
                u[3*j][i]=p;u[3*j+1][i]=p*cos(a);u[3*j+2][i]=p*sin(a);
                p*=(i-15.5)/16;
            }
            if(extra>0){u[cols-2][i]=cos(2*PI*extra*t);u[cols-1][i]=sin(2*PI*extra*t);}
        }
        // Reorthogonalize before forming cross products (slow drive, less than one cycle).
        var z=new double[2*cols][P];
        for(int i=0;i<cols;i++){
            for(int repeat=0;repeat<2;repeat++)for(int j=0;j<i;j++){
                double a=dot(u[i],u[j]);
                for(int t=0;t<32;t++)u[i][t]-=a*u[j][t];
            }
            double norm=sqrt(dot(u[i],u[i]));
            if(!(norm>1e-11))throw new IllegalStateException("rank deficient");
            for(int t=0;t<32;t++)u[i][t]/=norm;
            for(int h=0;h<2;h++)System.arraycopy(u[i],0,z[cols*h+i],32*h,32);
        }
        return z;
    }
    static double[] target(int column) {
        double[] y=new double[N];y[column]=1;return y;
    }
    // Return the residual direction v so SSE = v' M v for any compatible block.
    static double[] fit(double[][] m,double[][] z,double[] target){
        int n=z.length;
        double[][] a=new double[n][n];
        double[] rhs=new double[n],v=target.clone(),tmp=new double[P];
        for(int i=0;i<n;i++){
            for(int j=0;j<P;j++)tmp[j]=dot(z[i],m[j]);
            for(int j=0;j<=i;j++){
                double q=dot(z[j],tmp);
                for(int k=0;k<j;k++)q-=a[i][k]*a[j][k];
                if(i==j){
                    if(!(q>1e-9))throw new IllegalStateException("singular Gram");
                    a[i][j]=sqrt(q);
                }else a[i][j]=q/a[j][j];
            }
            for(int j=0;j<N;j++)if(target[j]!=0)rhs[i]+=target[j]*dot(z[i],m[j]);
            for(int j=0;j<i;j++)rhs[i]-=a[i][j]*rhs[j];
            rhs[i]/=a[i][i];
        }
        for(int i=n-1;i>=0;i--){
            for(int j=i+1;j<n;j++)rhs[i]-=a[j][i]*rhs[j];
            rhs[i]/=a[i][i];
            for(int t=0;t<P;t++)v[t]-=rhs[i]*z[i][t];
        }
        return v;
    }
    static double loss(double[][] m,double[] v){
        double x=0;
        for(int j=0;j<N;j++)if(v[j]!=0)x+=v[j]*dot(v,m[j]);
        return x;
    }
}
