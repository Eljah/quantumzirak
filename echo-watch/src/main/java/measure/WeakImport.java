package measure;

import java.io.*;
import java.nio.file.*;
import java.nio.*;
import java.nio.channels.FileChannel;
import java.security.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Layout and checksums pin both uncompressed HDF5 files. Only grouped statistics are saved. */
public final class WeakImport {
    static final String[] NAMES={"qnl.h5","qnl20.h5"};
    static final String[] SHA={
        "12ed593dc613826883c019739b63be020efac6dcfcf5d8b5cc808fe5ac905a51",
        "b1cf537ff11a7223642d8b4cf9c4ec66164f4a831daeec8f757cd55a1ba5cb92"};
    static void check(boolean ok){if(!ok)throw new IllegalArgumentException("wrong source, layout or nonfinite value");}
    static double[][] array(ByteBuffer f,int offset,int n,int m){
        var d=f.slice(offset,8*n*m).order(ByteOrder.LITTLE_ENDIAN).asDoubleBuffer();
        double[][] v=new double[n][m]; for(double[] u:v)d.get(u);return v;
    }
    static double[] levels(double[][] v,int start,int width){
        double[] ans=new double[v.length];
        for(int i=0;i<v.length;i++){
            for(int j=0;j<width;j++)ans[i]+=v[i][start+j];
            ans[i]/=width;
        }
        return ans;
    }
    static double mean(double[] z,int n){double s=0;for(int i=0;i<n;i++)s+=z[i];return s/n;}
    static void forecast(PrintWriter out,String prefix,String part,double[] x,double[] y,double[] label){
        int n=x.length,train=n/2,m=n-train;
        double p=mean(label,train),mx=mean(x,train),my=mean(y,train);
        double xx=0,xy=0,yy=0,xc=0,yc=0;
        for(int i=0;i<train;i++){
            double a=x[i]-mx,b=y[i]-my;
            xx+=a*a;xy+=a*b;yy+=b*b;xc+=a*(label[i]-p);yc+=b*(label[i]-p);
        }
        double det=xx*yy-xy*xy;
        check(det>0);
        double u=(xc*yy-yc*xy)/det,v=(yc*xx-xc*xy)/det;
        double baseline=0,observed=0,control=0;
        for(int i=0;i<m;i++){
            int j=train+i;
            double pred=max(0,min(1,p+u*(x[j]-mx)+v*(y[j]-my)));
            baseline+=pow(label[j]-p,2);observed+=pow(label[j]-pred,2);
            control+=pow(label[train+(i+m/2)%m]-pred,2);
        }
        out.printf("%s,%s,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
                prefix,part,train,m,p,u,v,baseline,observed,control);
    }
    static double[] features(double[][] obj,int l,int m,boolean rebin){
        int n=obj.length; double[] v=new double[m];
        for(double[] x:obj){
            for(int t=0;t<m;t++){
                int k=l+t;
                v[t]+=rebin?(x[2*k]+x[2*k+1])*.5:x[k];
            }
        }
        for(int t=0;t<m;t++)v[t]/=n;
        return v;
    }
    static void summarize(PrintWriter out,PrintWriter ac,String prefix,String mode,int dt,double[][] i,double[][] q){
        boolean pair=mode.equals("rebin");
        int n=i.length,len=3200/dt,left=800/dt-(mode.equals("filtered")?1:0);
        double[] dif=new double[len],cov=new double[1+400/dt],var=new double[len+1];
        double[] z=new double[len+1];
        for(double[][] c:new double[][][]{i,q}){
            double[] mean=features(c,left,len+1,pair);
            for(double[] row:c){
                for(int j=0;j<=len;j++){
                    int h=j+left;
                    z[j]=(pair?(row[2*h]+row[2*h+1])*.5:row[h])-mean[j];
                    var[j]+=z[j]*z[j];
                    if(j>0){double d=z[j]-z[j-1];dif[j-1]+=d*d;}
                }
                for(int lag=1;lag<cov.length;lag++){
                    double sum=0;
                    for(int j=lag;j<=len;j++)sum+=z[j-lag]*z[j];
                    cov[lag]+=sum;
                }
            }
        }
        for(int lag=1;lag<cov.length;lag++){
            double a=0,b=0;for(int j=lag;j<=len;j++){a+=var[j-lag];b+=var[j];}
            ac.printf("%s,%s,%d,%d,%.12g\n",prefix,mode,dt,lag*dt,cov[lag]/sqrt(a*b));
        }
        out.print(prefix+","+mode+","+dt+","+n);
        for(double d:dif){check(d>0&&Double.isFinite(d));out.printf(",%.12g",d/n);}
        out.print("\n");
    }
    static void process(Path folder,int h,PrintWriter shortSteps,PrintWriter times,PrintWriter target,PrintWriter ac)throws Exception {
        Path file=folder.resolve(NAMES[h]);
        MessageDigest md=MessageDigest.getInstance("SHA-256");
        try(var in=new DigestInputStream(new BufferedInputStream(Files.newInputStream(file)),md)){in.transferTo(OutputStream.nullOutputStream());}
        check(HexFormat.of().formatHex(md.digest()).equals(SHA[h]));
        try(var ch=FileChannel.open(file,StandardOpenOption.READ)){
            ByteBuffer f=ch.map(FileChannel.MapMode.READ_ONLY,0,ch.size()).order(ByteOrder.LITTLE_ENDIAN);
            int count=0,shortCount=0;
            for(String line:Files.readAllLines(Path.of("data/weak_layout.csv"))){
                String[] v=line.split(","); if(!v[0].equals(NAMES[h]))continue;
                int t=Integer.parseInt(v[2]),dt=(int)Double.parseDouble(v[10]),duration=5*t*dt;
                boolean shortRun=duration<4400;
                if(shortRun&&(h!=1||t<28))continue;
                int n=Integer.parseInt(v[3]),m=Integer.parseInt(v[4]);
                check(dt==(h==0?40:20)&&m==5*t+1+h&&Double.parseDouble(v[14])==dt);
                String prefix=dt+","+v[1]+","+duration;
                if(shortRun){
                    double[] d=new double[80];
                    for(int z=5;z<=6;z++){
                        double[][] a=array(f,Integer.parseInt(v[z]),n,m);
                        for(int j=0;j<80;j++){
                            double mean=0;
                            for(double[] row:a)mean+=row[41+j]-row[40+j];
                            for(double[] row:a){
                                double delta=row[41+j]-row[40+j]-mean/n;
                                d[j]+=delta*delta;
                            }
                        }
                    }
                    shortSteps.print(prefix+",binned,20,"+n);
                    for(double val:d)shortSteps.printf(",%.12g",val/n);
                    shortSteps.print("\n");
                    shortCount++;
                    continue;
                }
                double[] label=new double[n];
                for(int r=0;r<n;r++){
                    label[r]=f.getLong(Integer.parseInt(v[9])+8*r);
                    check(label[r]==0||label[r]==1);
                }
                for(int k=0;k<=1;k++){
                    double[][] i=array(f,Integer.parseInt(v[5+2*k]),n,m);
                    double[][] q=array(f,Integer.parseInt(v[6+2*k]),n,m);
                    summarize(times,ac,prefix,k==0?"binned":"filtered",dt,i,q);
                    if(k==0){
                        if(dt==20)summarize(times,ac,prefix,"rebin",40,i,q);
                        int w=400/dt;
                        for(int j:new int[]{0, duration/dt-w})
                            forecast(target,prefix,j==0?"early":"late",levels(i,j,w),levels(q,j,w),label);
                    }
                }
                count++;
            }
            check(count==(h==0?57:21)&&shortCount==(h==0?0:48));
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        try(var times=Files.newBufferedWriter(Path.of("data/weak_steps.txt"),UTF_8);
            var t=new PrintWriter(times);
            var hold=new PrintWriter("data/short_steps.txt",UTF_8);
            var p=new PrintWriter("data/weak_forecast.csv",UTF_8);
            var a=new PrintWriter("data/weak_autocov.csv",UTF_8)){
            p.println("dt_ns,basis,duration_ns,segment,train,test,train_rate,beta_i,beta_q,baseline_sse,forecast_sse,shift_sse");
            a.println("dt_ns,basis,duration_ns,mode,step_ns,lag_ns,correlation");
            for(int h=0;h<2;h++)process(Path.of(args[0]),h,hold,t,p,a);
            check(!hold.checkError()&&!t.checkError()&&!a.checkError()&&!p.checkError());
        }
    }
}
