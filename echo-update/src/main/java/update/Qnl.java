package update;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Nested linear predictors using the same measurement windows and tests. */
public final class Qnl {
    static final int P=64, N=67, B=9999;
    static final String[] MODES={"slow","middle","fast"};
    record Model(String id,int phase,double[][] basis){}
    record Group(String file,String axis,int ns,int train,int test,double[][] a,double[][] b){}
    record Pool(String file,String axis,List<Group> groups,Group train,Group late,Group filtered){}
    record Loss(Group g,double sum,double shift,double refit,double injection){}
    static List<Model> models(){
        List<Model> res=new ArrayList<>();
        res.add(new Model("mean",0,new double[0][P]));
        for(int n:new int[]{10,4,5,8,12,16}){
            double[][] z=new double[2*n][P];
            for(int h=0;h<2;h++)for(int j=0;j<n;j++)for(int t=0;t<32;t++)
                z[n*h+j][32*h+t]=cos(PI*(t+.5)*j/32);
            res.add(new Model("dct"+n,0,z));
        }
        for(int w:new int[]{1,2,4,8,16})for(int off=0;off<w;off++){
            int n=32/w+(off>0?1:0);
            double[][] z=new double[n*2][P];
            for(int h=0;h<2;h++)for(int t=0;t<32;t++)
                z[h*n+(t+(w-off)%w)/w][h*32+t]=1;
            res.add(new Model("block"+(40*w),off*40,z));
        }
        return res;
    }
    static double[][] read(DataInputStream d,int size,double scale)throws IOException{
        if(d.readInt()!=size)throw new IOException("group size mismatch");
        var x=new double[N][N];
        for(int j=0;j<N;j++)for(int k=j;k<N;k++)x[j][k]=x[k][j]=d.readInt()*scale/1e5;
        return x;
    }
    static void add(double[][] a,double[][] b){
        for(int j=0;j<N;j++)for(int k=0;k<N;k++)a[j][k]+=b[j][k];
    }
    static List<Pool> data()throws IOException{
        List<Pool> out=new ArrayList<>();
        var rows=Files.readAllLines(Path.of("data/qnl_groups.csv"));
        try(var bin=new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of("data/qnl_gram.bin"))))){
            if(bin.readInt()!=0x514e4c31)throw new IOException("bad header");
            int line=1;
            for(String file:MODES)for(String axis:List.of("X","Y","Z")){
                var list=new ArrayList<Group>();
                var tr=new double[N][N];var te=new double[N][N];int train=0,test=0;
                for(int t=2000;t<=(file.equals("slow")?8000:5000);t+=200){
                    String[] a=rows.get(line++).split(",");
                    if(!a[0].equals(file)||!a[1].equals(axis)||Integer.parseInt(a[2])!=t)throw new IOException("misaligned");
                    int n=Integer.parseInt(a[4]),m=Integer.parseInt(a[5]);train+=n;test+=m;
                    var u=read(bin,n,1);var v=read(bin,m,1);
                    add(tr,u);add(te,v);list.add(new Group(file,axis,t,n,m,u,v));
                }
                int nt=train+test;
                out.add(new Pool(file,axis,list,new Group(file,axis,0,train,test,tr,te),
                        new Group(file,axis,0,train,test,read(bin,nt,64),read(bin,nt,64)),
                        new Group(file,axis,0,train,test,read(bin,nt,64),read(bin,nt,64))));
            }
            if(bin.read()!=-1||line!=rows.size())throw new IOException("length mismatch");
        }
        return out;
    }
    static double dot(double[] a,double[] b){
        double x=0;
        for(int j=0;j<a.length;j++)x+=a[j]*b[j];
        return x;
    }
    // Cholesky of the projected Gram matrix. Rows already centered at training means.
    static double[] weights(double[][] gram,double[][] z,int target){
        int n=z.length;
        var a=new double[n][n];var c=new double[n];var tmp=new double[P];
        for(int j=0;j<n;j++){
            for(int u=0;u<P;u++)tmp[u]=dot(z[j],gram[u]);
            c[j]=dot(z[j],gram[target]);
            for(int k=0;k<=j;k++){
                double x=dot(z[k],tmp);
                for(int u=0;u<k;u++)x-=a[j][u]*a[k][u];
                if(j==k){
                    if(x<=1e-9)throw new IllegalStateException("singular projection "+x);
                    a[j][j]=sqrt(x);
                } else a[j][k]=x/a[k][k];
            }
        }
        for(int j=0;j<n;j++){
            for(int k=0;k<j;k++)c[j]-=a[j][k]*c[k];
            c[j]/=a[j][j];
        }
        var w=new double[P];
        for(int j=n-1;j>=0;j--){
            for(int k=j+1;k<n;k++)c[j]-=a[k][j]*c[k];
            c[j]/=a[j][j];
            for(int u=0;u<P;u++)w[u]+=z[j][u]*c[j];
        }
        return w;
    }
    static double loss(double[][] g,double[] w,int col){
        double x=g[col][col]-2*dot(w,g[col]);
        for(int j=0;j<P;j++)x+=w[j]*dot(w,g[j]);
        return x;
    }
    static List<Loss> predict(Model m,List<Pool> pools,int mode,PrintWriter rows,PrintWriter kernels){
        var ans=new ArrayList<Loss>();
        for(var p:pools){
            var g=mode==0?p.train:mode==1?p.late:p.filtered;
            var w=weights(g.a,m.basis,64);var v=weights(g.a,m.basis,65);var s=weights(g.a,m.basis,66);
            if(mode==0&&(m.id.equals("dct10")||m.id.equals("block40")||m.id.equals("block320")))
                for(int i=0;i<32;i++)kernels.printf("%s,%s,%s,%d,%d,%.11f,%.11f%n",g.file,g.axis,m.id,m.phase,1440-40*i,w[i],w[i+32]);
            for(var r:mode==0?p.groups:List.of(g)){
                var l=new Loss(r,loss(r.b,w,64),loss(r.b,w,65),loss(r.b,v,65),loss(r.b,s,66));
                ans.add(l);
                if(mode==0)rows.printf("%s,%s,%d,%d,%s,%d,%.12f,%.12f,%.12f,%.12f%n",g.file,g.axis,r.ns,r.test,m.id,m.phase,
                        l.sum/r.test,l.shift/r.test,l.refit/r.test,l.injection/r.test);
            }
        }
        return ans;
    }
    static void summary(PrintWriter out,String variant,String file,String axis,Model model,List<Loss> v,List<Loss> ref){
        double total=0,shift=0,refit=0,inj=0,d=0;
        int n=0;
        Map<String,double[]> clusters=new LinkedHashMap<>();
        for(int j=0;j<v.size();j++){
            var l=v.get(j);var r=l.g;
            if(!file.equals("all")&&!r.file.equals(file)||!axis.equals("all")&&!r.axis.equals(axis))continue;
            double diff=l.sum-ref.get(j).sum;
            var part=clusters.computeIfAbsent(r.file+"_"+r.ns,k->new double[2]);
            part[0]+=diff;part[1]+=r.test;
            n+=r.test;total+=l.sum;shift+=l.shift;refit+=l.refit;inj+=l.injection;d+=diff;
        }
        int k=clusters.size();
        out.printf("%s,%s,%s,%s,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f",variant,file,axis,model.id,model.phase,model.basis.length,n,
                total/n,shift/n,refit/n,inj/n,d/n);
        if(variant.equals("main")){
            double se=0;
            for(double[] u:clusters.values())se+=pow(u[0]-u[1]*d/n,2);
            se=sqrt(se*k/(k-1))/n;
            Random rng=new Random(240172L);
            int hits=0;
            for(int b=0;b<B;b++){
                double x=0;
                for(double[] u:clusters.values())x+=rng.nextBoolean()?u[0]:-u[0];
                if(x>=d-1e-10)hits++;
            }
            out.printf(",%d,%.12f,%d,%.5f%n",k,se,hits,(hits+1.)/(B+1));
        }else out.println(",,,,");
    }
    static PrintWriter out(String file,String header)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/qnl_"+file+".csv")));w.println(header);return w;
    }
    public static void run()throws Exception{
        var pools=data();var models=models();
        try(var groups=out("groups","file,axis,t_ns,n,model,offset_ns,mse,shift_mse,refit_shift_mse,injection_mse");
            var kernels=out("kernels","file,axis,model,offset_ns,lag_ns,w_I,w_Q");
            var stats=out("summary","variant,file,axis,model,offset_ns,parameters,n,mse,shift_mse,refit_shift_mse,injection_mse,minus_dct10,clusters,se,hits,p_one")){
            for(int mode=0;mode<3;mode++){
                String name=new String[]{"main","guard480","filtered"}[mode];
                var ref=predict(models.get(1),pools,mode,new PrintWriter(Writer.nullWriter()),new PrintWriter(Writer.nullWriter()));
                for(var m:models){
                    var v=predict(m,pools,mode,groups,kernels);
                    for(String file:List.of("all","slow","middle","fast")){
                        summary(stats,name,file,"all",m,v,ref);
                        if(mode==0&&(m.id.equals("dct10")||m.id.equals("mean")||m.id.equals("block320")))
                            for(String axis:List.of("X","Y","Z"))summary(stats,name,file,axis,m,v,ref);
                    }
                }
            }
        }
    }
}
