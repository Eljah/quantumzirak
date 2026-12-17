package power;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Final bit predicted from time weights plus one matrix of quadratic Fourier features. */
public final class Outcomes {
    static final int D=31, B=19999;
    static final String[] AXES={"X","Y","Z"};
    record Group(int ns,int n,double[][] gram) {}
    record Axis(double[][] train,List<Group> groups) {}
    record Mode(String file,double rabi,double candidate,Axis[] axes) {}
    record Model(String name,double f,int offset,int count) {}
    record Score(int n,double base,double full,double gain,double se,int hit,double p) {}
    static double[][] read(DataInputStream stream)throws IOException {
        var g=new double[D][D];
        for(int i=0;i<D;i++)for(int j=i;j<D;j++){
            double scale=(i>=29?128.:1.)*(j>=29?128.:1.);
            g[i][j]=g[j][i]=stream.readInt()*scale/1e8;
        }
        return g;
    }
    static List<Mode> load()throws IOException {
        var settings=Files.readAllLines(Path.of("data/outcome_params.csv"));
        var index=Files.readAllLines(Path.of("data/outcome_groups.csv"));
        var modes=new ArrayList<Mode>();
        int next=1;
        try(var d=new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of("data/outcome.bin"))))){
            if(d.readInt()!=0x4f503236)throw new IOException("invalid outcome header");
            for(var s:settings.subList(1,settings.size())){
                String[] row=s.split(",");
                String id=row[0];
                double rabi=Double.parseDouble(row[1]), candidate=Double.parseDouble(row[2]);
                var axes=new Axis[3];
                int stop=id.equals("0.0103")||id.equals("0.0171")?5000:8000;
                for(int i=0;i<3;i++){
                    var train=read(d);
                    var groups=new ArrayList<Group>();
                    for(int ns=3200;ns<=stop;ns+=200){
                        String[] a=index.get(next++).split(",");
                        if(!id.equals(a[0])||!AXES[i].equals(a[1])||Integer.parseInt(a[2])!=ns)
                            throw new IOException("misordered outcomes");
                        groups.add(new Group(ns,Integer.parseInt(a[5]),read(d)));
                    }
                    axes[i]=new Axis(train,groups);
                }
                modes.add(new Mode(id,rabi,candidate,axes));
            }
            if(d.read()!=-1||modes.size()!=6||next!=index.size())throw new IOException("wrong outcome length");
        }
        for(var m:modes)if(m.candidate!=modes.get(0).candidate)throw new IOException("different candidates");
        return modes;
    }

    // Solve the normal equations for the linear basis plus the requested extras.
    // Return a vector giving residual SSE as v' G v in each test duration.
    static double[] fit(double[][] matrix,Model model,int target){
        int n=12+model.count;
        var col=new int[n];
        var a=new double[n][n];
        var b=new double[n];
        for(int i=0;i<n;i++){
            col[i]=i<12?i:i-12+model.offset;
            for(int j=0;j<=i;j++){
                double s=matrix[col[i]][col[j]];
                for(int k=0;k<j;k++)s-=a[i][k]*a[j][k];
                if(i==j){
                    if(!(s>1e-9))throw new IllegalStateException("singular outcome fit");
                    a[i][i]=sqrt(s);
                }else a[i][j]=s/a[j][j];
            }
            b[i]=matrix[col[i]][target];
            for(int j=0;j<i;j++)b[i]-=a[i][j]*b[j];
            b[i]/=a[i][i];
        }
        var v=new double[D];v[target]=1;
        for(int i=n-1;i>=0;i--){
            for(int j=i+1;j<n;j++)b[i]-=a[j][i]*b[j];
            b[i]/=a[i][i];
            v[col[i]]=-b[i];
        }
        return v;
    }
    static double sse(double[][] m,double[] v){
        double x=0;
        for(int i=0;i<D;i++)for(int j=0;j<D;j++)x+=v[i]*m[i][j]*v[j];
        return x;
    }
    static Score eval(Mode m,Model model,int target,PrintWriter rows){
        int k=m.axes[0].groups.size();
        Model basic=new Model("linear",0,0,0);
        int[] count=new int[k];double[] d=new double[k];
        double base=0,full=0;int n=0;
        for(int i=0;i<3;i++){
            var ax=m.axes[i];
            double[] u=fit(ax.train,basic,target),v=fit(ax.train,model,target);
            for(int j=0;j<k;j++){
                var r=ax.groups.get(j);
                double first=sse(r.gram,u),second=sse(r.gram,v);
                base+=first;full+=second;d[j]+=first-second;count[j]+=r.n;n+=r.n;
                if(rows!=null)rows.printf(Locale.ROOT,"%s,%s,%s,%d,%d,%.12f,%.12f%n",
                        m.file,model.name,AXES[i],r.ns,r.n,first,second);
            }
        }
        double diff=0,se=0;
        for(double s:d)diff+=s;
        for(int i=0;i<k;i++)se+=pow(d[i]-diff*count[i]/n,2);
        se=sqrt(se*k/(k-1))/n;
        int hits=0;
        Random rng=new Random(260172L);
        for(int b=0;b<B;b++){
            double x=0;
            for(double s:d)x+=rng.nextBoolean()?s:-s;
            if(x>=diff-1e-10)hits++;
        }
        return new Score(n,base/n,full/n,diff/n,se,hits,(hits+1.)/(B+1));
    }
    static List<Model> specs(Mode m){
        return List.of(new Model("clock320",3.125,12,4),new Model("previous",9.25,16,4),
                new Model("candidate",m.candidate,20,4),new Model("rabi",m.rabi,24,4),
                new Model("broadband",0,28,1));
    }
    public static void run()throws Exception{
        var modes=load();
        Files.createDirectories(Path.of("results"));
        try(var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/outcome.csv")));
            var g=new PrintWriter(Files.newBufferedWriter(Path.of("results/outcome_groups.csv")));
            var a=new PrintWriter(Files.newBufferedWriter(Path.of("results/outcome_summary.csv")))){
            w.println("file,target,model,f_mhz,n,base_mse,full_mse,gain,se,hits,p_one");
            g.println("file,model,axis,t_ns,n,base_sse,full_sse");
            a.println("target,model,n,base_mse,full_mse,gain,positive_modes,max_p,adjusted_p");
            double best=modes.get(0).candidate;
            int family=best==9.25||best==3.125?2:3;
            for(int target=29;target<=30;target++)for(int j=0;j<5;j++){
                String name=target==29?"bit":"shift";
                double p=0,base=0,full=0;
                int positive=0,n=0;
                for(var m:modes){
                    var model=specs(m).get(j);
                    var s=eval(m,model,target,target==29?g:null);
                    p=max(p,s.p);
                    n+=s.n;base+=s.base*s.n;full+=s.full*s.n;
                    if(s.gain>0)positive++;
                    w.printf(Locale.ROOT,"%s,%s,%s,%.8f,%d,%.12f,%.12f,%.12f,%.12f,%d,%.5f%n",
                            m.file,name,model.name,model.f,s.n,s.base,s.full,s.gain,s.se,s.hit,s.p);
                }
                a.printf(Locale.ROOT,"%s,%s,%d,%.12f,%.12f,%.12f,%d,%.5f,",name,specs(modes.get(0)).get(j).name,
                        n,base/n,full/n,(base-full)/n,positive,p);
                if(target==29&&j<3)a.printf(Locale.ROOT,"%.5f",min(1,family*p));
                a.println();
            }
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
