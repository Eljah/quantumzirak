package update;

import java.io.PrintWriter;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Tomographic unitary bounds and phase-control contrasts, Minev et al. arXiv v3. */
public final class Minev {
    private record Shot(double t,double x,double y,double z,double g,double r) {}
    private record Marker(double phi,double g,double d) {
        double q(int channel) {
            return switch(channel) {
                case 0 -> (g-d)/(g+d);
                case 1 -> g-d;
                case 2 -> g+d;
                default -> throw new IllegalArgumentException();
            };
        }
    }
    private record Wave(double a,double b,double c) {
        double at(double phase){return a+b*sin(phase)+c*cos(phase);}
        double mag(){return hypot(b,c);}
    }
    private static PrintWriter table(String name,String header)throws Exception{
        var out=new PrintWriter(Files.newBufferedWriter(Path.of("results","minev_"+name+".csv")));
        out.println(header);
        return out;
    }
    private static double sq(double x){return x*x;}
    private static double cmin(double r,double z){
        return sqrt(max(0,sq(max(0,2*r-1))-z*z));
    }
    private static double d(String a){return Double.parseDouble(a);}
    private static List<String[]> input(String name)throws Exception{
        return Files.readAllLines(Path.of("data","minev_"+name+".csv")).stream()
                .skip(1).map(s->s.split(",")).toList();
    }

    // Full least squares with intercept, retaining actual angular positions.
    private static Wave fit(List<Marker> scan,int channel,int omit) {
        int n=0;
        double y=0,s=0,c=0,ss=0,cc=0,sc=0,sy=0,cy=0;
        for(int j=0;j<scan.size();j++)if(j!=omit){
            Marker p=scan.get(j);
            double u=sin(p.phi),v=cos(p.phi),z=p.q(channel);
            n++;y+=z;s+=u;c+=v;ss+=u*u;cc+=v*v;sc+=u*v;sy+=u*z;cy+=v*z;
        }
        ss-=s*s/n;cc-=c*c/n;sc-=s*c/n;sy-=s*y/n;cy-=c*y/n;
        double det=ss*cc-sc*sc;
        if(det<1e-9)throw new IllegalStateException("singular phase fit");
        double b=(cc*sy-sc*cy)/det,e=(ss*cy-sc*sy)/det;
        return new Wave((y-s*b-c*e)/n,b,e);
    }
    private static double rms(List<Marker> scan,int channel,Wave w) {
        double ss=0;
        for(Marker p:scan)ss+=sq(w.at(p.phi)-p.q(channel));
        return sqrt(ss/scan.size());
    }

    public static void run() throws Exception {
        var times=input("time");
        var phases=input("phase");
        if(times.size()!=59||phases.size()!=124)throw new AssertionError("missing data");
        Files.createDirectories(Path.of("results"));
        try(var bounds=table("bounds","drive,t_us,pg,diag_ceiling,unitary_ceiling,excess,c_obs,c_required,stress_ceiling,stress_excess,stress_c_required");
            var contrast=table("contrast","drive,channel,mid_offset,mid_sin,mid_cos,mid_A,random_offset,random_sin,random_cos,random_A,diff_A,unregistered_floor,omit_floor,omit_ceil,rmse_const,rmse_harm");
            var cross=table("cross","drive,n_times,n_over_diag,n_over_stress,t_nearest_us,t_zero_us,c_interp,rmse_predicted_sine,rmse_unitary,rmse_diag_violation,max_abs_open_check")){
            for(String mode:new String[]{"on","off"}){
                List<Shot> a=new ArrayList<>();
                for(String[] r:times)if(r[0].equals(mode))a.add(new Shot(d(r[1]),d(r[2]),d(r[3]),d(r[4]),d(r[5]),d(r[6])));
                List<Marker> mid=new ArrayList<>(),ctl=new ArrayList<>();
                for(String[] r:phases)if(r[0].equals(mode))
                    (r[1].equals("mid")?mid:ctl).add(new Marker(d(r[3]),d(r[4]),d(r[5])));
                if(mid.size()!=31 || ctl.size()!=31 || a.size()!=(mode.equals("on")?32:27))throw new AssertionError();
                int over=0,overStress=0;
                double s1=0,s2=0,err=0;
                Shot near=a.get(0),left=null,right=null;
                for(var p:a){
                    double z=abs(p.z),c=hypot(p.x,p.y);
                    double diag=(1+z)*.5,unit=(1+hypot(z,c))*.5;
                    // Stress scenario only: 0.03 outside GD can be reassigned, 0.03 absolute errors in Z and reversal.
                    double worstZ=min(1,z+.03),stress=min(1,.97*(1+worstZ)*.5+.03+.03);
                    double required=cmin(p.r,p.z),worstC=cmin((p.r-.06)/.97,worstZ);
                    if(p.r>diag)over++;
                    if(p.r>stress)overStress++;
                    s1+=sq(unit-p.r);
                    s2+=sq(max(p.r-diag,0));
                    err=max(err,abs(p.g-(1-p.z)*.5));
                    if(z<abs(near.z))near=p;
                    if(p.z<0)left=p;
                    if(p.z>=0&&right==null)right=p;
                    bounds.printf(Locale.ROOT,"%s,%.2f,%.7f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",
                            mode,p.t,p.r,diag,unit,p.r-diag,c,required,stress,p.r-stress,worstC);
                }
                if(err>3e-6||right==null||left==null||abs(right.t-left.t-.26)>1e-8)throw new AssertionError("not paired");
                double u=-left.z/(right.z-left.z);
                double t=left.t+u*(right.t-left.t);
                double c=hypot(left.x+u*(right.x-left.x),left.y+u*(right.y-left.y));
                cross.printf(Locale.ROOT,"%s,%d,%d,%d,%.2f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",
                        mode,a.size(),over,overStress,near.t,t,c,rms(mid,0,new Wave(0,c,0)),
                        sqrt(s1/a.size()),sqrt(s2/a.size()),err);
                for(int ch=0;ch<3;ch++){
                    final int channel=ch;
                    Wave w=fit(mid,ch,-1),v=fit(ctl,ch,-1);
                    double lo=1e10,hi=0;
                    for(int i=0;i<mid.size();i++)for(int j=0;j<ctl.size();j++){
                        Wave h=fit(mid,ch,i),k=fit(ctl,ch,j);
                        double diff=hypot(h.b-k.b,h.c-k.c);
                        lo=min(lo,diff);hi=max(hi,diff);
                    }
                    contrast.printf(Locale.ROOT,"%s,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",
                            mode,new String[]{"normalized","difference","sum"}[ch],w.a,w.b,w.c,w.mag(),v.a,v.b,v.c,v.mag(),
                            hypot(w.b-v.b,w.c-v.c),abs(w.mag()-v.mag()),lo,hi,
                            rms(mid,ch,new Wave(mid.stream().mapToDouble(m->m.q(channel)).average().orElseThrow(),0,0)),rms(mid,ch,w));
                }
            }
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
