package meter;

import java.util.*;
import java.nio.file.*;
import java.io.*;
import static java.lang.Math.*;

/** Mid-circuit fluorescence readout on neutral atoms. All inputs are published experimental points. */
public final class Atom {
    static final String[][] pairs={
        {"yb_read","yb_hidden"},{"yb_read","yb_idle"},{"yb_ancilla","yb_hidden"},
        {"lee_strong","lee_idle"},{"lee_weak","lee_idle"},{"lee_weak","lee_strong"},
        {"deist_fluor","deist_idle"},{"deist_trans","deist_idle"}
    };
    record Observation(int j,double phi,double y,double err){}
    record Fringe(double a,double b,double c,double chi,double radius) {
        double v(){return 2*hypot(b,c);}
        double phi(){return atan2(c,b);}
        double lo(){return max(0,v()-radius);}
        double hi(){return v()+radius;}
    }
    static double wrap(double x){return atan2(sin(x),cos(x));}
    static Fringe fit(List<Observation> obs,boolean bars){
        // Linear regression P=a+b cos(phi)+c sin(phi), with and without error-bar weights.
        double[][] A=new double[3][7];
        for(var p:obs){
            double[] x={1,cos(p.phi),sin(p.phi)};
            double w=bars?1/(p.err*p.err):1;
            for(int i=0;i<3;i++){
                for(int k=0;k<3;k++)A[i][k]+=w*x[i]*x[k];
                A[i][3]+=w*x[i]*p.y;
                A[i][4+i]=1;
            }
        }
        for(int i=0;i<3;i++){
            double d=A[i][i];
            if(d<=0)throw new IllegalStateException("Singular regression");
            for(int k=0;k<7;k++)A[i][k]/=d;
            for(int j=0;j<3;j++)if(i!=j){
                d=A[j][i];
                for(int k=0;k<7;k++) A[j][k]-=d*A[i][k];
            }
        }
        double a=A[0][3],b=A[1][3],c=A[2][3],chi=0;
        for(var p:obs)chi+=pow((p.y-a-b*cos(p.phi)-c*sin(p.phi))/(bars?p.err:1.),2);
        int df=obs.size()-3;
        double r2=df*(pow(.025,-2./df)-1);
        double lmax=.5*(A[1][5]+A[2][6]+hypot(A[1][5]-A[2][6],2*A[1][6]));
        double radius=2*sqrt(lmax*r2*max(bars?1:0,chi/df));
        return new Fringe(a,b,c,chi,radius);
    }
    static PrintWriter out(String file,String header)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/atom_"+file+".csv")));
        w.println(header);return w;
    }
    static List<String[]> read(String file)throws IOException{
        return Files.readAllLines(Path.of("data/atom_"+file+".csv")).stream().skip(1).map(s->s.split(",")).toList();
    }
    static double val(String[] s,int i){return Double.parseDouble(s[i]);}
    static void global()throws IOException{
        Map<String,List<Observation>> groups=new LinkedHashMap<>();
        for(var r:read("ramsey"))groups.computeIfAbsent(r[0],k->new ArrayList<>())
            .add(new Observation(Integer.parseInt(r[1]),val(r,3),val(r,4),val(r,5)));
        try(var f=out("fits","series,method,n,offset,cos,sin,contrast,phase_rad,weighted_rss,lo,hi");
            var g=out("ratios","on,reference,method,V_on,V_ref,ratio,lo,hi,delta_phi_rad,in_phase,abs_event_cap,ratio_event_cap")){
            for(boolean bars:new boolean[]{false,true}){
                String method=bars?"bars":"ols";
                var fits=new HashMap<String,Fringe>();
                for(var e:groups.entrySet()){
                    Fringe s=fit(e.getValue(),bars);
                    fits.put(e.getKey(),s);
                    f.printf(Locale.ROOT,"%s,%s,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",
                        e.getKey(),method,e.getValue().size(),s.a,s.b,s.c,s.v(),s.phi(),s.chi,s.lo(),s.hi());
                }
                for(var p:pairs){
                    Fringe u=fits.get(p[0]),v=fits.get(p[1]);
                    double delta=wrap(u.phi()-v.phi());
                    double lo=u.lo()/v.hi();
                    g.printf(Locale.ROOT,"%s,%s,%s,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",
                        p[0],p[1],method,u.v(),v.v(),u.v()/v.v(),lo,u.hi()/v.lo(),delta,
                        u.v()/v.v()*cos(delta),max(0,1-u.lo()),max(0,1-lo));
                }
            }
        }
    }
    static void geometry()throws IOException{
        var rows=read("distance");
        try(var w=out("geometry","method,x_min_plot,x_max_plot,delta_V,se_independent,se_max,x_half_linear")){
            for(String kind:List.of("fluor","trans")){
                var group=rows.stream().filter(r->r[0].equals(kind)).toList();
                String[] a=group.get(0),b=group.get(group.size()-1),z=group.get(1);
                double half=val(a,2)+(val(z,2)-val(a,2))*(.5-val(a,3))/(val(z,3)-val(a,3));
                w.printf(Locale.ROOT,"%s,%.7f,%.7f,%.9f,%.9f,%.9f,%.7f%n",kind,val(a,2),val(b,2),val(b,3)-val(a,3),
                    hypot(val(a,4),val(b,4)),val(a,4)+val(b,4),half);
            }
        }
    }
    record Site(int row,int col,Fringe f,Fringe even,Fringe odd){}
    static double[] metrics(List<Site> a){
        double sum=0,b=0,c=0;
        int n=a.size();
        for(var s:a){sum+=s.f.v();b+=s.f.b;c+=s.f.c;}
        double pooled=2*hypot(b,c)/n,phase=atan2(c,b);
        double sq=0,cv=0;
        for(var s:a){
            sq+=pow(wrap(s.f.phi()-phase),2);
            cv+=s.even.v()*cos(s.odd.phi()-s.even.phi())+s.odd.v()*cos(s.odd.phi()-s.even.phi());
        }
        double base=0;
        for(int k=0;k<2;k++){
            double r=0,i=0;
            for(var s:a){var f=k==0?s.even:s.odd;r+=f.b;i+=f.c;}
            double p=atan2(i,r);
            for(var s:a){var f=k==0?s.odd:s.even;base+=f.v()*cos(f.phi()-p);}
        }
        return new double[]{sum/n,pooled,sum/n-pooled,sqrt(sq/n),cv/(2*n),base/(2*n),(cv-base)/(2*n)};
    }
    static void splits(Map<Integer,List<Observation>> map)throws IOException{
        try(var w=out("splits","train_mask,local_cv,common_cv,gain_cv")){
            for(int mask=0;mask<(1<<11);mask++){
                if(Integer.bitCount(mask)!=5)continue;
                int bits=mask;
                List<Site> sites=new ArrayList<>();
                for(var p:map.values()){
                    var a=p.stream().filter(x->(bits>>x.j&1)==1).toList();
                    var b=p.stream().filter(x->(bits>>x.j&1)==0).toList();
                    sites.add(new Site(0,0,fit(p,false),fit(a,false),fit(b,false)));
                }
                var m=metrics(sites);
                w.printf(Locale.ROOT,"%d,%.10f,%.10f,%.10f%n",mask,m[4],m[5],m[6]);
            }
        }
    }
    static void sites()throws IOException{
        var map=new TreeMap<Integer,List<Observation>>();
        for(var r:read("sites"))map.computeIfAbsent(Integer.parseInt(r[0])*10+Integer.parseInt(r[1]),k->new ArrayList<>())
            .add(new Observation(Integer.parseInt(r[2]),val(r,4),val(r,5),1));
        splits(map);
        List<Site> sites=new ArrayList<>();
        try(var w=out("sitefits","row,col,n,V,phi,even_V,even_phi,odd_V,odd_phi")){
            for(var e:map.entrySet()){
                var p=e.getValue();
                var s=new Site(e.getKey()/10,e.getKey()%10,fit(p,false),fit(p.stream().filter(v->v.j%2==0).toList(),false),fit(p.stream().filter(v->v.j%2==1).toList(),false));
                sites.add(s);
                w.printf(Locale.ROOT,"%d,%d,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",
                    s.row,s.col,p.size(),s.f.v(),s.f.phi(),s.even.v(),s.even.phi(),s.odd.v(),s.odd.phi());
            }
        }
        double[] est=metrics(sites);
        String[] names={"mean_V","pooled_V","apparent_loss","phase_rms_rad","local_cv","common_cv","gain_cv"};
        try(var w=out("alignment","metric,estimate,jackknife_site_se,jackknife_row_se")){
            double[][] se=new double[2][est.length];
            for(int k=0;k<2;k++){
                int m=k==0?sites.size():10;
                double[][] z=new double[m][];
                for(int i=0;i<m;i++){
                    var copy=new ArrayList<>(sites);int row=i;
                    if(k==0)copy.remove(i);else copy.removeIf(s->s.row==row);
                    z[i]=metrics(copy);
                }
                for(int j=0;j<est.length;j++){
                    double mean=0,v=0;
                    for(var q:z)mean+=q[j]/m;
                    for(var q:z)v+=pow(q[j]-mean,2);
                    se[k][j]=sqrt(v*(m-1.)/m);
                }
            }
            for(int j=0;j<est.length;j++)w.printf(Locale.ROOT,"%s,%.10f,%.10f,%.10f%n",names[j],est[j],se[0][j],se[1][j]);
        }
    }
    public static void run()throws IOException{
        Files.createDirectories(Path.of("results"));global();geometry();sites();
    }
    public static void main(String[] args)throws IOException{run();}
}
