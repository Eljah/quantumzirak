package scramble;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;

/** Reprocess digitized Mi et al. panels S13B, 4B, S6B. No dependencies. */
public final class Otoc {
    private static final Path RESULTS = Path.of("results");
    private static final int N = 100;

    private record Echo(int i, double a, double b, double c) {}
    private record Point(int nd, double signal, double error, double snr, double perDecade, double net) {}
    private static double sq(double x) { return x*x; }
    private static double outside(double ratio) { return Math.max(0, ratio - 1); }
    private static double median(double[] array) {
        java.util.Arrays.sort(array);
        return (array[49]+array[50])/2;
    }
    private static void save(String file, StringBuilder text) throws IOException {
        Files.writeString(RESULTS.resolve("otoc_"+file+".csv"),text);
    }
    private static List<String> rows(String name) throws IOException {
        return Files.readAllLines(Path.of("data", "otoc_"+name+".csv")).stream().skip(1).toList();
    }
    private static void echoes() throws IOException {
        List<Echo> raw = new ArrayList<>();
        StringBuilder pairs = new StringBuilder("i,sigma0,sigma1,sigma2,c_no_butterfly,c_clifford\n");
        double[] ratios = new double[N];
        double sA=0,sB=0,sAB=0,sAA=0,sBB=0;
        for (String line : rows("s13b")) {
            String[] f=line.split(",");
            int i=Integer.parseInt(f[0]);
            if(i!=raw.size() || i>=N || f.length!=4) throw new IOException(line);
            double a=(219-Double.parseDouble(f[1]))/2320;
            double signed=(121.25-Double.parseDouble(f[2]))/755;
            double b=Math.abs(signed);
            double c=(118.5-Double.parseDouble(f[3]))/1005;
            if(!(a>4./2320 && b>4./755 && Math.abs(c)<=1)) throw new IOException(line);
            raw.add(new Echo(i,a,b,Math.abs(c)));
            pairs.append(String.format("%d,%.8f,%.8f,%.8f,%.8f,%.8f%n",i,a,signed,c,c/a,c/b));
            ratios[i]=b/a;
            sA+=a; sB+=b; sAA+=sq(a); sBB+=sq(b); sAB+=a*b;
        }
        if(raw.size()!=N) throw new IOException("Expected 100 instances");
        save("echoes",pairs);
        double corr=(N*sAB-sA*sB)/Math.sqrt((N*sAA-sq(sA))*(N*sBB-sq(sB)));
        StringBuilder controls = new StringBuilder("n,mean_sigma0,mean_abs_sigma1,median_abs_sigma1_over_sigma0,pearson\n");
        controls.append(String.format("%d,%.8f,%.8f,%.8f,%.8f%n",N,sA/N,sB/N,median(ratios),corr));
        save("controls",controls);
        StringBuilder bounds = new StringBuilder("normalization,px,n_abs_ref_gt_echo_min,n_abs_ref_gt_echo_max,n_out_min,n_out_max,rms_excess_min,rms_excess_max,paper_rmse\n");
        for (boolean ref : new boolean[]{false,true}) {
            for (int pad : new int[]{0,1,2,3,4}) {
                int nLo=0,nHi=0,refLo=0,refHi=0;
                double mseLo=0,mseHi=0;
                for (Echo e : raw) {
                    double da=pad/2320.,db=pad/755.,dc=pad/1005.;
                    if(e.b-db>e.a+da) refLo++;
                    if(e.b+db>e.a-da) refHi++;
                    double denominator=ref?e.b:e.a, delta=ref?db:da;
                    double lo=Math.max(e.c-dc,0)/(denominator+delta);
                    double hi=(e.c+dc)/(denominator-delta);
                    if(lo>1) nLo++;
                    if(hi>1) nHi++;
                    mseLo+=sq(outside(lo)); mseHi+=sq(outside(hi));
                }
                bounds.append(String.format("%s,%d,%d,%d,%d,%d,%.8f,%.8f,%.3f%n",
                    ref?"clifford":"no_butterfly",pad,refLo,refHi,nLo,nHi,
                    Math.sqrt(mseLo/N),Math.sqrt(mseHi/N),ref?.157:.250));
            }
        }
        save("sensitivity",bounds);
    }

    private static void matched() throws IOException {
        Map<Integer,Point> high=new TreeMap<>(), low=new TreeMap<>();
        StringBuilder values=new StringBuilder("panel,ns,nd,ideal_sd,rmse,snr_calculated,snr_read,stat_est,net_rms\n");
        for(String line : rows("matched")) {
            String[] f=line.split(",");
            boolean main=f[0].equals("4B");
            int ns=Integer.parseInt(f[1]),nd=Integer.parseInt(f[2]);
            double x=Double.parseDouble(f[3]), y=Double.parseDouble(f[4]);
            double z=Double.parseDouble(f[5]), h=Double.parseDouble(f[6]);
            double nsRead=main?160+(x-66)/5.5:150+(x-188)/3.32;
            double base=main?175:163.5, step=main?209:247.5;
            double signal=.1*Math.pow(10,(base-y)/step), err=.1*Math.pow(10,(base-z)/step);
            double snr=signal/err, read=main?3+(42.5-h)/80.75:3+(44-h)/120.5;
            if(Math.abs(nsRead-ns)>.5 || Math.abs(snr-read)>.025 ||
                (!main&&!f[0].equals("S6B")) || (main?nd<=24:nd!=24)) throw new IOException(line);
            double statPx=Double.parseDouble(f[7]);
            double stat=.1*Math.pow(10,main?(98.5-statPx)/343.5:(163.5-statPx)/247.5);
            if(!(err>stat && stat>0)) throw new IOException(line);
            double net=Math.sqrt(sq(err)-sq(stat));
            Point p=new Point(nd,signal,err,snr,step,net);
            if((main?high:low).put(ns,p)!=null) throw new IOException(line);
            values.append(String.format("%s,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",f[0],ns,nd,signal,err,snr,read,stat,net));
        }
        if(high.size()!=2 || !high.keySet().equals(low.keySet())) throw new IOException("Unmatched iSWAP counts");
        save("reconstructed",values);
        StringBuilder contrast=new StringBuilder("ns,nd_low,nd_high,sd_ratio,rmse_ratio,rmse_min_2px,rmse_max_2px,snr_ratio,snr_min_2px,snr_max_2px,net_ratio\n");
        for(int ns : high.keySet()) {
            Point a=high.get(ns), b=low.get(ns);
            double factor=Math.pow(10,2/a.perDecade+2/b.perDecade);
            double r=a.error/b.error,t=a.snr/b.snr;
            contrast.append(String.format("%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",
                ns,b.nd,a.nd,a.signal/b.signal,r,r/factor,r*factor,t,t/sq(factor),t*sq(factor),a.net/b.net));
        }
        save("contrast",contrast);
    }
    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(RESULTS);
        echoes();
        matched();
    }
}
