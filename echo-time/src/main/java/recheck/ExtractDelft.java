package recheck;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.time.LocalDateTime;
import java.util.*;
import java.util.zip.ZipFile;

/**
 * Reconstruct the authors' accepted Bell trials in recorded time order.
 * Hensen et al. (2015, 2016), 4TU.ResearchData, General Terms of Use.
 * https://doi.org/10.4121/uuid:6e19e9b2-4a2d-40b5-8dd3-a660bf3c0a31
 * https://doi.org/10.4121/uuid:53644d31-d862-4f9f-9ad2-0b571874b829
 * Timing and acceptance conventions from the analysis examples in those archives.
 * Input: two original ZIPs. Output: delft1.csv, delft2.csv. No network needed.
 */
public final class ExtractDelft {
    static final String SHA1_DATA="c28eb0f075759aef620a0b2e00a70fd675ce712bc8214d11c103f5a3d29492c0";
    static final String SHA2_DATA="876967e1cbe402b775d25392b773386325499b2343b18bf401d1825f2008a176";
    private static final String HEADER="dataset,timestamp,a,x,b,y,day,run,detector,psi,win,source_row\n";
    private static void verify(boolean yes,String what) {
        if(!yes) throw new IllegalArgumentException(what);
    }
    private record Period(String entry,String detector,int channel0,int channel1,int width,int raw,int valid) {}
    private static final Period FIRST=new Period("bell_open_data.txt","original",5426350,5425700,52450,4746,245);
    private static final Period OLD=new Period("bell_open_data_2_old_detector.txt","old",5426000,5425100,50000,1047,56);
    private static final Period NEW=new Period("bell_open_data_2_new_detector.txt","new",5425300,5425100,50000,2871,244);
    private static int readout(int t) { return t>10620 && t<=14320 ? 1 : -1; } // ns
    private static boolean recentlyInvalid(int gap) { return gap>0 && gap<=250; }
    private static boolean accepted(int[] v, Period p, int psi) {
        if(p==FIRST && psi>0) return false;
        int w1=v[3]-(v[4]==0?p.channel0:p.channel1);
        int w2=v[5]-(v[6]==0?p.channel0:p.channel1)-250000;
        // For psi-plus in Delft 2, shorten the second window to reduce afterpulsing.
        int limit=psi<0?p.width:(v[6]==0?4000:2500);
        return w1>=0 && w1<p.width && w2>=0 && w2<limit // ps
            && v[13]==0 && v[14]==0 && !recentlyInvalid(v[15]) && !recentlyInvalid(v[16]);
    }
    static void extract(Path src,Path out,int experiment) throws Exception {
        verify(experiment==1 || experiment==2,"Unknown experiment");
        boolean first=experiment==1;
        String label="delft"+experiment;
        var md=MessageDigest.getInstance("SHA-256");
        verify(HexFormat.of().formatHex(md.digest(Files.readAllBytes(src))).equals(first?SHA1_DATA:SHA2_DATA),
            "Unexpected SHA-256 for "+src);
        int n=0,wins=0;
        int[][] counts=new int[2][4], sums=new int[2][4];
        LocalDateTime last=null;
        var rows=new StringBuilder(HEADER);
        try(ZipFile z=new ZipFile(src.toFile())){
            for(Period p:first?List.of(FIRST):List.of(OLD,NEW)){
                var entry=Objects.requireNonNull(z.getEntry(p.entry));
                int row=0,kept=0;
                try(var in=new BufferedReader(new InputStreamReader(z.getInputStream(entry),StandardCharsets.US_ASCII))){
                    for(String line;(line=in.readLine())!=null;){
                        row++;
                        String[] r=line.split(",",-1);
                        verify(r.length==17,"invalid row");
                        String timestamp=r[0].replace(' ','T');
                        LocalDateTime time=LocalDateTime.parse(timestamp);
                        verify(last==null || last.isBefore(time),"time order");
                        last=time;
                        int[] v=new int[17];
                        for(int j=1;j<v.length;j++)v[j]=Integer.parseInt(r[j]);
                        verify((v[4]|v[6]|v[7]|v[8])>>>1==0 && v[15]>=0 && v[16]>=0,"bad field");
                        int psi=v[4]==v[6]?1:-1;
                        if(!accepted(v,p,psi))continue;
                        int a=v[7],b=v[8],x=readout(v[11]),y=readout(v[12]);
                        int h=(psi+1)/2,ab=2*a+b;
                        int signed=x*y*(1-2*a*(b^h));
                        int win=(1+signed)/2;
                        n++;kept++;wins+=win;
                        counts[h][ab]++;sums[h][ab]+=signed;
                        rows.append(label+","+timestamp+","+a+","+x+","+b+","+y+","+v[1]+","+v[2]+","+p.detector+","+psi+","+win+","+row+"\n");
                    }
                }
                verify(row==p.raw && kept==p.valid,"coverage "+p.entry);
            }
        }
        verify(n==(first?245:300) && wins==(first?196:237),"trial and win counts");
        double combined=0;
        for(int h=0;h<(first?1:2);h++){
            int size=Arrays.stream(counts[h]).sum();
            double s=0;
            for(int i=0;i<4;i++)s+=sums[h][i]/(double)counts[h][i];
            combined+=size*s/n;
            System.out.printf(Locale.ROOT,"%s psi=%+d n=%d S=%.9f%n",label,2*h-1,size,s);
        }
        verify(Math.round(100*combined)==(first?242:235),"CHSH");
        Files.createDirectories(out);
        Files.writeString(out.resolve(label+".csv"),rows,StandardCharsets.US_ASCII);
        System.out.printf(Locale.ROOT,"%s wins=%d/%d S=%.9f%n",label,wins,n,combined);
    }
    public static void main(String[] args)throws Exception{
        if(args.length!=3)throw new IllegalArgumentException("ExtractDelft d1.zip d2.zip output_directory");
        for(int i=1;i<=2;i++)extract(Path.of(args[i-1]),Path.of(args[2]),i);
    }
}
