package measure;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.function.ToDoubleFunction;

import static java.lang.Math.*;

/**
 * Zeno test based on the mean T1 curves of Harrington, Monroe and Murch (2017).
 * No per-shot data or cross-point noise covariance are inferred from a plot.
 */
public final class Zeno {
    private Zeno() {}
    private static final double DIGIT = .03; // microseconds, sensitivity scenario
    private static final Path RESULTS = Path.of("results");
    private record Point(double x, double base, double eBase, double time, double eTime,
                         double reported, double eReported) {
        double ratio() { return time / base; }
        double impliedScale() { return (1+reported)/ratio(); }
        double envelope(int dir, double bars) {
            double den = base-dir*(bars*eBase+DIGIT);
            if (den<=0) throw new IllegalArgumentException("Unbounded denominator");
            return (time+dir*(bars*eTime+DIGIT))/den;
        }
    }
    private static List<Point> data(List<String> rows, String protocol, int rate) {
        var result=new ArrayList<Point>();
        for(String row:rows) {
            var a=row.split(",");
            if (!a[0].equals(protocol)) continue;
            double[] v=Arrays.stream(a,1,12).mapToDouble(Double::parseDouble).toArray();
            Point p=new Point(v[0],v[1],v[2],v[2*rate+1],v[2*rate+2],v[2*rate+5],v[2*rate+6]);
            if (!(p.base>0 && p.time>0 && p.eBase>0 && p.eTime>0 && p.eReported>0 &&
                    (result.isEmpty() || p.x==result.get(result.size()-1).x+.25)))
                throw new IllegalArgumentException("Invalid digitized scan");
            result.add(p);
        }
        if (result.size()!=(protocol.equals("fixed")?37:41))
            throw new IllegalArgumentException("Incomplete digitized scan");
        return result;
    }
    private static double mean(List<Point> pts, ToDoubleFunction<Point> f) {
        return pts.stream().mapToDouble(f).average().orElseThrow();
    }
    private static List<Point> band(List<Point> pts,double lo,double hi) {
        return pts.stream().filter(p->lo<=abs(p.x)&&abs(p.x)<=hi).toList();
    }
    private static double median(double[] x) {
        var v=x.clone();
        Arrays.sort(v);
        return (v[(v.length-1)/2]+v[v.length/2])/2;
    }
    private static double contrast(List<Point> rows) {
        return mean(band(rows,0,.125),Point::ratio)/mean(band(rows,.75,1.5),Point::ratio);
    }

    // Interpolate the measured unperturbed rate, keeping the mean of the outer
    // observations outside the scan. Only a relative spectral shape is needed.
    private static final class Spectrum {
        final List<Point> pts;
        final double lo,hi,tail;
        Spectrum(List<Point> pts) {
            this.pts=pts;
            lo=pts.get(0).x;
            hi=pts.get(pts.size()-1).x;
            tail=mean(pts.stream().filter(p->abs(p.x)>4).toList(),p->1/p.base);
        }
        double at(double x) {
            if(x<lo || x>hi) return tail;
            int i=min(pts.size()-2,(int)floor((x-lo)*4));
            double a=(x-lo)*4-i;
            return (1-a)/pts.get(i).base+a/pts.get(i+1).base;
        }
        // Unit-area squared sinc filter with repetition rate r in MHz.
        double broadened(double x,double r,int subdivisions) {
            int count=(pts.size()-1)*subdivisions;
            double dx=.25/subdivisions;
            double value=0;
            for(int j=0;j<=count;j++){
                double f=lo+dx*j;
                double t=PI*(f-x)/r;
                double sinc=abs(t)<1e-12?1:StrictMath.sin(t)/t;
                value+=(at(f)-tail)*sinc*sinc*((j==0||j==count)?.5:1);
            }
            return tail+dx*value/r;
        }
        // Instantaneous periodic pi flips give a square-wave modulation.
        // The omitted lines are in the constant extrapolated part of the spectrum.
        double split(double x,double r) {
            double sum=tail;
            for(int j=-16;j<16;j++){
                double q=j+.5;
                sum+=(at(x+q*r)-tail)/(PI*PI*q*q);
            }
            return sum;
        }
    }
    private static double rmse(List<Point> evaluation, ToDoubleFunction<Point> residual) {
        return sqrt(mean(evaluation,p->{double r=residual.applyAsDouble(p); return r*r;}));
    }
    private static void curve(String protocol,int rate,List<Point> pts,PrintWriter prediction,
                              PrintWriter comparisons) {
        var bath=new Spectrum(pts);
        var broad=new HashMap<Point,Double>();
        var split=new HashMap<Point,Double>();
        double maxError=0;
        for(Point p:pts) {
            double value=bath.broadened(p.x,rate,100);
            maxError=max(maxError,abs((1/value-1/bath.broadened(p.x,rate,200))/p.base));
            broad.put(p,1/(p.base*value));
            split.put(p,1/(p.base*bath.split(p.x,rate)));
        }
        var far=pts.stream().filter(p->abs(p.x)>4).toList();
        var inner=pts.stream().filter(p->abs(p.x)<4).toList();
        var offset=inner.stream().filter(p->abs(p.x)>=.25).toList();
        double rawScale=mean(far,Point::ratio), corrScale=mean(far,p->1+p.reported);
        double broadScale=mean(far,broad::get),splitScale=mean(far,split::get);
        ToDoubleFunction<Point> b=p->broad.get(p)/broadScale, c=p->split.get(p)/splitScale;
        for(Point p:pts) {
            prediction.printf(Locale.ROOT,"%s,%d,%.3f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",
                   protocol,rate,p.x,p.ratio(),p.reported,p.ratio()/rawScale,(1+p.reported)/corrScale,
                   b.applyAsDouble(p),c.applyAsDouble(p),p.impliedScale());
        }
        for(String origin:List.of("raw","reported")){
            ToDoubleFunction<Point> y=origin.equals("raw")?p->p.ratio()/rawScale:p->(1+p.reported)/corrScale;
            for(var region:List.of(inner,offset)){
                double best=mean(region,y);
                comparisons.printf(Locale.ROOT,"%s,%d,%s,%s,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.9g%n",
                    protocol,rate,origin,region==inner?"inside":"omit_center",region.size(),
                    rmse(region,p->y.applyAsDouble(p)-1),best,rmse(region,p->y.applyAsDouble(p)-best),
                    rmse(region,p->y.applyAsDouble(p)-b.applyAsDouble(p)),
                    rmse(region,p->y.applyAsDouble(p)-c.applyAsDouble(p)),maxError);
            }
        }
    }
    private static void contrastSummary(String protocol,int rate,List<Point> pts,PrintWriter out) {
        var central=band(pts,0,.125);
        var wing=band(pts,.75,1.5);
        var alternate=band(pts,1,2);
        double at=mean(central,Point::ratio),off=mean(wing,Point::ratio);
        out.printf(Locale.ROOT,"%s,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f",
                protocol,rate,central.size(),wing.size(),mean(central,p->p.base),mean(central,p->p.time),
                at,off,contrast(pts),at/mean(alternate,Point::ratio));
        for(double bars:new double[]{2,3}){
            double lo=mean(central,p->p.envelope(-1,bars))/mean(wing,p->p.envelope(1,bars));
            double hi=mean(central,p->p.envelope(1,bars))/mean(wing,p->p.envelope(-1,bars));
            out.printf(Locale.ROOT,",%.8f,%.8f",lo,hi);
        }
        out.printf(Locale.ROOT,",%.8f,%.8f%n",mean(central,p->p.reported),mean(wing,p->p.reported));
    }
    private static void calibration(int rate,List<Point> pts,PrintWriter out){
        double[] implied=pts.stream().mapToDouble(Point::impliedScale).toArray();
        double text=rate==1?.867:.637;
        var zero=pts.stream().filter(p->p.x==0).findFirst().orElseThrow();
        var far=pts.stream().filter(p->abs(p.x)>4).toList();
        double empirical=median(implied);
        out.printf(Locale.ROOT,"%d,%.6f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",
            rate,text,empirical,Arrays.stream(implied).min().orElseThrow(),Arrays.stream(implied).max().orElseThrow(),
            1/mean(far,Point::ratio),zero.reported,zero.ratio()*text-1,zero.ratio()*empirical-1,
            rmse(pts,p->p.ratio()*text-1-p.reported),rmse(pts,p->p.ratio()*empirical-1-p.reported));
    }
    private static void peaks()throws IOException{
        var rows=Files.readAllLines(Path.of("data/zeno_peaks.csv"));
        if(rows.size()!=4)throw new IllegalArgumentException("expected reference and two peaks");
        double[] x=rows.stream().skip(1).mapToDouble(s->Double.parseDouble(s.split(",")[1])).toArray();
        try(var w=writer("peaks")){
            w.println("reference_MHz,lower_offset_MHz,upper_offset_MHz,measured_spacing_MHz,model_spacing_MHz");
            w.printf(Locale.ROOT,"%.6f,%.6f,%.6f,%.6f,2.000000%n",x[0],x[1]-x[0],x[2]-x[0],x[2]-x[1]);
        }
    }
    private static PrintWriter writer(String label)throws IOException {
        return new PrintWriter(Files.newBufferedWriter(RESULTS.resolve("zeno_"+label+".csv")));
    }
    public static void main(String[] args)throws IOException {
        Files.createDirectories(RESULTS);
        var input=Files.readAllLines(Path.of("data/zeno.csv"));
        peaks();
        try(var effects=writer("contrast");var comparison=writer("models");
            var pred=writer("curves");var audit=writer("scale")){
            effects.println("protocol,rate_MHz,n_center,n_flank,center_T0_us,center_T_us,R_center,R_flank,contrast,contrast_alt,stress2_lo,stress2_hi,stress3_lo,stress3_hi,F_center,F_flank");
            pred.println("protocol,rate_MHz,detuning_MHz,T_over_T0,reported_F,raw_normalized,reported_normalized,broad_normalized,split_normalized,ratio_of_reported_to_raw");
            comparison.println("protocol,rate_MHz,source,region,n,rmse_one,best_constant,rmse_constant,rmse_broad,rmse_split,max_quadrature_difference");
            audit.println("rate_MHz,quoted_scale,median_implied,min_implied,max_implied,outer_normalization,F_at_zero_reported,F_at_zero_quoted_scale,F_at_zero_median_scale,rmse_quoted,rmse_median");
            for(String s:List.of("energy","random","fixed"))for(int rate=1;rate<=2;rate++){
                var rows=data(input,s,rate);
                contrastSummary(s,rate,rows,effects);
                curve(s,rate,rows,pred,comparison);
                if(s.equals("random"))calibration(rate,rows,audit);
            }
            if(effects.checkError()||comparison.checkError()||pred.checkError()||audit.checkError())
                throw new IOException("Could not save Zeno data");
        }
    }
}
