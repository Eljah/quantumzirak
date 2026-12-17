package update;

import java.util.*;
import static update.Qnl.*;
import static java.lang.StrictMath.*;

/** Exploratory controls: same number of features, one more temporal moment,
 * or a clock aligned to the start of each drive. */
final class Alignment {
    static double[][] average(double[][] z,int offset){
        var copy=new double[z.length][P];
        for(int k=0;k<z.length;k++)for(int h=0;h<2;h++){
            for(int a=0;a<32;){
                int b=a==0&&offset>0?offset:min(a+8,32);
                double s=0;for(int t=a;t<b;t++)s+=z[k][32*h+t];
                Arrays.fill(copy[k],32*h+a,32*h+b,s/(b-a));
                a=b;
            }
        }
        return copy;
    }
    static double[][] slope(int off){
        var rows=new ArrayList<double[]>();
        for(int h=0;h<2;h++)for(int a=0;a<32;){
            int b=a==0&&off>0?off:min(a+8,32);
            double[] x=new double[P],d=new double[P];
            for(int t=a;t<b;t++){x[32*h+t]=1;d[32*h+t]=t-(a+b-1)*.5;}
            rows.add(x);if(b>a+1)rows.add(d);
            a=b;
        }
        return rows.toArray(double[][]::new);
    }
    static double[][] transform(Group g,int s,double[][] base){
        return average(base,floorMod(40*s-(g.ns()-1440),320)/40);
    }
    static double[][] project(double[][] m,double[][] z){
        double[][] r=new double[N][N];
        var tmp=new double[P];
        for(int j=0;j<z.length;j++){
            for(int t=0;t<P;t++)tmp[t]=dot(z[j],m[t]);
            for(int k=0;k<z.length;k++)r[j][k]=dot(z[k],tmp);
            r[j][64]=r[64][j]=dot(z[j],m[64]);
        }
        return r;
    }
    static double[] from(double[] x,double[][] z){
        double[] v=new double[P];
        for(int i=0;i<z.length;i++)for(int j=0;j<P;j++)v[j]+=x[i]*z[i][j];
        return v;
    }
    static void run()throws Exception{
        var pools=data();var models=models();double[][] base=models.get(1).basis();
        double[][] eye=new double[20][P];
        for(int j=0;j<20;j++)eye[j][j]=1;
        try(var w=out("start","file,axis,t_ns,n,offset_ns,mse");
            var u=out("alignment","file,offset_ns,n,block_mse,equal_size_dct_mse,linear_mse,start_mse,dct10_mse")){
            for(int s=0;s<8;s++){
                var b=models.get(14+s).basis();
                if(!models.get(14+s).id().equals("block320")||models.get(14+s).phase()!=40*s)throw new AssertionError();
                var alt=models.get(s==0?2:3).basis();
                if(b.length!=alt.length)throw new AssertionError();
                double[] total=new double[6];
                for(String mode:MODES){
                    double[] v=new double[6];
                    for(var p:pools)if(p.file().equals(mode)){
                        var projected=new double[N][N];
                        for(var g:p.groups())add(projected,project(g.a(),transform(g,s,base)));
                        var coef=weights(projected,eye,64);
                        var common=p.train();
                        v[0]+=common.test();
                        v[1]+=loss(common.b(),weights(common.a(),b,64),64);
                        v[2]+=loss(common.b(),weights(common.a(),alt,64),64);
                        v[3]+=loss(common.b(),weights(common.a(),slope(s),64),64);
                        v[5]+=loss(common.b(),weights(common.a(),base,64),64);
                        for(var g:p.groups()){
                            double val=loss(g.b(),from(coef,transform(g,s,base)),64);
                            v[4]+=val;
                            w.printf("%s,%s,%d,%d,%d,%.12f%n",mode,g.axis(),g.ns(),g.test(),40*s,val/g.test());
                        }
                    }
                    for(int i=0;i<6;i++)total[i]+=v[i];
                    emit(u,mode,s,v);
                }
                emit(u,"all",s,total);
            }
        }
    }
    static void emit(java.io.PrintWriter u,String label,int s,double[] v){
        u.printf("%s,%d,%d",label,s*40,(int)v[0]);
        for(int i=1;i<6;i++)u.printf(",%.12f",v[i]/v[0]);
        u.println();
    }
}
