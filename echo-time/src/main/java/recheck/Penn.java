package recheck;

import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.*;
import static java.lang.StrictMath.*;

/** Experimental photon timestamps in five Penn PECS runs. Input: pinned ZIP from penn-qel. */
public final class Penn {
    private static final String REV="b34a7bf964333f86124451d96992fa6304280255";
    private static final String[] HASH={
        "bee2b548e7498fffb2d6444466a77c0b0aa5f8d47c9c9ec8fbe960b228a6b829",
        "068162823f1907a542ff0ceb3c97cf24dca6ff8dcd65327d8c835aaff5289759",
        "2f7a72a9afb55e536b60e75a600139ef5de26d15982af5242bd0336ac8e1d22d",
        "f088a6cf6049b7d9bb88bfd25049c8fecd90adc7dd80da45bfd2ccb65ccae83c",
        "75b3c26b6770c740c9ee3c96638dfb9b6dedf45fc6d9b9cf76c4cbba9afcd2b6"
    };
    private static final int N=2048, RATE=1024, SECS=120, START=60, FREQ=940, RADIUS=8, MC=19999;
    private static final long TICKS=250_000_000_000L, WRAP=210_698_240L;
    private static final Path OUT=Path.of("results");
    private static final String[] RUNS={"1b","1c","1d","1e","1f"};
    static void check(boolean value,String msg){if(!value)throw new IllegalArgumentException(msg);}
    static PrintWriter out(String suffix,String header)throws IOException{
        PrintWriter w=new PrintWriter(Files.newBufferedWriter(OUT.resolve("penn_"+suffix+".csv")));
        w.print(header+"\n");return w;
    }
    static class Data {
        long[] ch=new long[2],minimum={Long.MAX_VALUE,Long.MAX_VALUE};
        int[] count=new int[SECS*RATE],pairs=new int[400];
        long wraps,records,sameBelow80;
        double[] psd=new double[N/2+1],score=new double[FREQ];
        double last;
    }
    static Data read(ZipFile z,int file)throws Exception{
        String path="photon-emission-correlation-spectroscopy-"+REV+
                "/time-tagged-time-resolved/Data/PicoHarp/1iPicoData_072121/"+
                RUNS[file]+"_W592_S40_Pol254_M0_G0_P100_tttr_072121.ptu";
        ZipEntry e=Objects.requireNonNull(z.getEntry(path));
        byte[] raw;
        try(InputStream stream=z.getInputStream(e)){raw=stream.readAllBytes();}
        check(HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(raw)).equals(HASH[file]),"PTU integrity");
        ByteBuffer in=ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);
        check(new String(raw,0,6,StandardCharsets.US_ASCII).equals("PQTTTR"),"PTU");
        in.position(16);
        Map<String,Long> tags=new TreeMap<>();
        for(;;){
            byte[] label=new byte[32];in.get(label);
            String key=new String(label,StandardCharsets.US_ASCII).trim();
            in.getInt();int type=in.getInt();long value=in.getLong();tags.put(key,value);
            if(type==0x2001ffff||type==0x2101ffff||type==0x4001ffff||type==0xffffffff)
                in.position(in.position()+Math.toIntExact(value));
            if(key.equals("Header_End"))break;
        }
        var d=new Data();d.records=tags.get("TTResult_NumberOfRecords");
        check(tags.get("Measurement_Mode")==2&&tags.get("TTResultFormat_TTTRRecType")==0x00010203&&
                tags.get("MeasDesc_AcquisitionTime")==120000&&in.remaining()==4*d.records&&
                Double.longBitsToDouble(tags.get("MeasDesc_GlobalResolution"))==4e-12,"expected PicoHarp T2");
        long last=-1;long[] previous={-1,-1};
        // Retain all hits in the preceding 201 ns, not only adjacent tags.
        long[] times=new long[1024];int[] channel=new int[1024];int first=0,end=0;
        while(in.hasRemaining()){
            int word=in.getInt(),a=word>>>28;
            if(a==15){check((word&0x0fffffff)==0,"marker");d.wraps++;continue;}
            check(a<=1,"channel");
            long t=d.wraps*WRAP+(word&0x0fffffff);
            check(t>=last&&t<TICKS*SECS,"time order");last=t;d.ch[a]++;
            d.count[(int)(t*RATE/TICKS)]++;
            if(previous[a]>=0){
                long gap=t-previous[a];d.minimum[a]=min(d.minimum[a],gap);
                if(gap<80*250)d.sameBelow80++;
            }
            previous[a]=t;
            while(first<end&&t-times[first&1023]>201*250)first++;
            for(int j=first;j<end;j++)if(channel[j&1023]!=a){
                long delta=(a==1?1:-1)*(t-times[j&1023]); // t1 - t0, in 4 ps ticks
                // Bin centre j+0.5 ns, with centre of candidate coincidence dip at +0.5 ns.
                int bin=Math.floorDiv((int)delta,250)+200;
                if(bin>=0&&bin<400)d.pairs[bin]++;
            }
            check(end-first<1024,"event queue");times[end&1023]=t;channel[end&1023]=a;end++;
        }
        check(d.ch[0]+d.ch[1]+d.wraps==d.records&&d.wraps==142382,"records");
        d.last=last/(double)TICKS;
        return d;
    }
    // Rectangular periodogram. Non-zero bins of the integer counts, no overlap.
    static void fft(double[] x,double[] y) {
        for(int i=1,j=0;i<N;i++){
            int bit=N>>1;while((j&bit)!=0){j^=bit;bit>>=1;}j^=bit;
            if(i<j){double v=x[j];x[j]=x[i];x[i]=v;}
        }
        for(int len=2;len<=N;len*=2)for(int k=0;k<len/2;k++){
            double a=cos(-2*PI*k/len),b=sin(-2*PI*k/len);
            for(int j=k;j<N;j+=len){
                int z=j+len/2;double u=x[z]*a-y[z]*b,v=x[z]*b+y[z]*a;
                x[z]=x[j]-u;y[z]=y[j]-v;x[j]+=u;y[j]+=v;
            }
        }
    }
    static void spectrum(Data d){
        int blocks=d.count.length/N;
        for(int block=0;block<blocks;block++){
            double[] x=new double[N],y=new double[N];double norm=0;
            for(int j=0;j<N;j++){x[j]=d.count[block*N+j];norm+=x[j]*x[j];}
            fft(x,y);double checkSum=0;
            for(int k=0;k<N;k++){
                double p=x[k]*x[k]+y[k]*y[k];checkSum+=p;
                if(k<=N/2)d.psd[k]+=p/blocks;
            }
            check(abs(checkSum/N-norm)<norm*1e-9,"Parseval");
        }
        for(int i=0;i<FREQ;i++){
            int k=START+i;double sum=0;
            for(int j=1;j<=RADIUS;j++)sum+=d.psd[k-j]+d.psd[k+j];
            d.score[i]=log(d.psd[k]*(2*RADIUS)/sum);
        }
    }
    static int peak(double[] a){int j=0;for(int i=1;i<a.length;i++)if(a[i]>a[j])j=i;return j;}
    static double hz(int j){return (j+START)/2.;}
    static void permute(Data[] d,int group,int candidate,int global,PrintWriter table){
        int nHold=0,nMax=0;
        long seed=911017+group;
        var rand=new SplittableRandom(seed);
        double hold=0,pooled=0;
        for(int i=1;i<5;i++)hold+=d[i].score[candidate];
        for(int i=0;i<5;i++)pooled+=d[i].score[global];
        int[] shifts=new int[5];
        for(int rep=0;rep<MC;rep++){
            double replica=0,best=Double.NEGATIVE_INFINITY;
            for(int start=0;start<FREQ;start+=group){
                for(int i=1;i<5;i++)shifts[i]=rand.nextInt(group);
                for(int j=0;j<group;j++){
                    double others=0;
                    for(int i=1;i<5;i++){
                        int ix=j+shifts[i];if(ix>=group)ix-=group;
                        others+=d[i].score[start+ix];
                    }
                    if(start+j==candidate)replica=others;
                    best=max(best,d[0].score[start+j]+others);
                }
            }
            if(replica>=hold-1e-12)nHold++;
            if(best>=pooled-1e-12)nMax++;
        }
        for(int a=0;a<2;a++){
            int hits=a==0?nHold:nMax;double p=(1.+hits)/(MC+1.);
            table.printf(Locale.ROOT,"%s,%.1f,%d,%.8f,%d,%d,%d,%.7g,%.7g\n",a==0?"holdout_1c_to_1f":"global_max",
                   hz(a==0?candidate:global),group,exp(a==0?hold/4:pooled/5),seed,MC,hits,p,min(1,4*p));
        }
    }
    static void output(Data[] d)throws IOException{
        int candidate=peak(d[0].score);double[] total=new double[FREQ];
        for(Data a:d)for(int j=0;j<FREQ;j++)total[j]+=a.score[j]/d.length;
        int global=peak(total);
        try(var s=out("runs","run,records,overflows,n0,n1,seconds,last_s,min0_ns,min1_ns,same_below_80ns,peak_hz,peak_ratio,ratio_first_candidate,ratio_global_candidate");
            var p=out("spectrum","hz,ratio_1b,ratio_1c,ratio_1d,ratio_1e,ratio_1f,geomean_1c_to_1f,geomean_all");
            var q=out("permutation","test,hz,shift_group_bins,geomean_power_ratio,seed,draws,exceed,p_mc,p_bonf4");
            var a=out("pairs","lag_left_ns,lag_right_ns,pairs_1b,pairs_1c,pairs_1d,pairs_1e,pairs_1f,total");
            var b=out("coincidences","run,central_3ns_count,side_100ns_count,central_over_side_density,neg32_40_count,pos32_40_count,peakbands_over_side_density")){
            for(int i=0;i<5;i++){
                Data t=d[i];int best=peak(t.score);
                s.printf(Locale.ROOT,"%s,%d,%d,%d,%d,%d,%.9f,%.3f,%.3f,%d,%.1f,%.8f,%.8f,%.8f\n",RUNS[i],t.records,t.wraps,t.ch[0],t.ch[1],SECS,t.last,
                        t.minimum[0]/250.,t.minimum[1]/250.,t.sameBelow80,hz(best),exp(t.score[best]),exp(t.score[candidate]),exp(t.score[global]));
            }
            for(int j=0;j<FREQ;j++){
                p.printf(Locale.ROOT,"%.1f",hz(j));
                for(Data t:d)p.printf(Locale.ROOT,",%.8f",exp(t.score[j]));
                p.printf(Locale.ROOT,",%.8f,%.8f\n",exp((5*total[j]-d[0].score[j])/4),exp(total[j]));
            }
            permute(d,FREQ,candidate,global,q);permute(d,20,candidate,global,q);
            for(int j=0;j<400;j++){
                a.print((j-200)+","+(j-199));long sum=0;
                for(Data t:d){sum+=t.pairs[j];a.print(","+t.pairs[j]);}a.print(","+sum+"\n");
            }
            for(int i=0;i<=5;i++){
                long center=0,side=0,neg=0,pos=0;
                for(int file=0;file<5;file++)if(i==5||file==i){
                    for(int lag=-200;lag<200;lag++){
                        int c=d[file].pairs[lag+200];
                        if(lag>=-1&&lag<2)center+=c;
                        if((lag>=-150&&lag< -100)||(lag>=100&&lag<150))side+=c;
                        if(lag>=-40&&lag< -32)neg+=c;
                        if(lag>=32&&lag<40)pos+=c;
                    }
                }
                b.printf(Locale.ROOT,"%s,%d,%d,%.8f,%d,%d,%.8f\n",i==5?"all":RUNS[i],center,side,center*100./(3*side),
                            neg,pos,(neg+pos)*100./(16*side));
            }
        }
    }
    public static void main(String[] args)throws Exception{
        if(args.length!=1)throw new IllegalArgumentException("java -cp target/classes recheck.Penn penn.zip");
        Files.createDirectories(OUT);Data[] d=new Data[5];
        try(ZipFile z=new ZipFile(args[0])){
            for(int i=0;i<5;i++){d[i]=read(z,i);spectrum(d[i]);}
        }
        output(d);
        System.out.println("Verified five PTU streams, 600 s total. Wrote five penn_*.csv tables.");
    }
}
