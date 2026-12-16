package sync;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Imaging losses over time and camera distance, CaltechData doi:10.22002/4m9sp-yzr58. */
public final class Atom {
    private static final int FIRST=16, STOP=991, DRAWS=19999;
    private static final String[] BANDS={"all","near","mid","far"};
    private static final long SEED=152025L;
    private record Loss(int movie,int time,int y,int x) {
        int band(Loss b) {
            int r=(y-b.y)*(y-b.y)+(x-b.x)*(x-b.x);
            return r<128*128 ? 1 : r<512*512 ? 2 : 3;
        }
    }
    private static class Audit {
        int sites, early, late, brightAgain, eligible, dark, isolated, losses;
        void scan(List<Loss> bag,int movie,int y,int x,String dips) {
            sites++;
            boolean[] dim=new boolean[1001];
            if (!dips.isEmpty()) for(String s:dips.split(" ")) {
                int hyphen=s.indexOf('-');
                Arrays.fill(dim,Integer.parseInt(s.substring(0,hyphen)),Integer.parseInt(s.substring(hyphen+1)),true);
            }
            int t=0;
            while(t<999 && !(dim[t] && dim[t+1] && dim[t+2])) t++;
            if(t<FIRST){early++;return;}
            eligible++;
            for(int k=FIRST;k<Math.min(t,STOP);k++){
                if(dim[k]) dark++;
                if(dim[k] && !dim[k-1] && !dim[k+1]) isolated++;
            }
            if(t>=STOP){if(t<999)late++;return;}
            int check=0;
            for(int j=STOP;j<1001;j++) if(dim[j])check++;
            if(check<8){brightAgain++;return;}
            bag.add(new Loss(movie,t,y,x));
            losses++;
        }
        String row(int cut,int movie) {
            return cut+","+movie+","+sites+","+early+","+eligible+","+dark+","+isolated+","+late+","+brightAgain+","+losses+"\n";
        }
    }
    private static class Counts {
        final int[] opportunities=new int[4], sync=new int[4];
        final double[] conditional=new double[4];
        final int[][] lag=new int[4][9];
        void add(Counts c){
            for(int i=0;i<4;i++){
                opportunities[i]+=c.opportunities[i];sync[i]+=c.sync[i];conditional[i]+=c.conditional[i];
                for(int d=0;d<=8;d++) lag[i][d]+=c.lag[i][d];
            }
        }
    }
    // Condition first on the identities of sites lost within this window.
    // The second null additionally fixes the number lost in every image.
    private static final class Block extends Counts {
        final int[] time, shuffled, iid;
        final int[][] pair;
        Block(List<Loss> sites){
            int n=sites.size();
            time=sites.stream().mapToInt(Loss::time).toArray();
            shuffled=time.clone(); iid=new int[n];pair=new int[n][n];
            for(int i=1;i<n;i++) for(int j=0;j<i;j++){
                int b=pair[i][j]=sites.get(i).band(sites.get(j));
                int dt=Math.abs(time[i]-time[j]);
                opportunities[0]++; opportunities[b]++;
                if(dt==0){sync[0]++;sync[b]++;}
                if(dt<=8){lag[0][dt]++;lag[b][dt]++;}
            }
            for(int k=0;k<4;k++) if(n>=2)
                conditional[k]=(double)opportunities[k]*sync[0]/opportunities[0];
        }
        void simulate(SplittableRandom r,int width,int[] t,int[] s){
            for(int i=time.length-1;i>=0;i--){
                iid[i]=r.nextInt(width);
                int j=r.nextInt(i+1), old=shuffled[i];
                shuffled[i]=shuffled[j];shuffled[j]=old;
            }
            for(int i=1;i<time.length;i++) for(int j=0;j<i;j++){
                if(iid[i]==iid[j]){t[0]++;t[pair[i][j]]++;}
                if(shuffled[i]==shuffled[j]){s[0]++;s[pair[i][j]]++;}
            }
        }
    }
    // Additional exploratory distance checks, chosen after inspecting the first analysis.
    private static void profile(StringBuilder dst,List<Loss> events,int cut){
        int[] edges={0,20,128,512,2048};
        for(int m=0;m<5;m++){
            Counts c=new Counts();
            int maxCount=0,maxTime=0,maxMovie=0;
            for(int movie=0;movie<3;movie++){
                if(m<3 && m!=movie) continue;
                for(int lo=FIRST+(m==4?25:0);lo<STOP;lo+=25){
                    List<Loss> list=new ArrayList<>();
                    int[] hits=new int[25];
                    for(Loss e:events) if(e.movie==movie && e.time>=lo && e.time<lo+25){
                        list.add(e);
                        int k=++hits[e.time-lo];
                        if(k>maxCount || (k==maxCount && e.time<maxTime)){
                            maxCount=k;maxTime=e.time;maxMovie=movie;
                        }
                    }
                    int total=0,same=0;int[] freq=new int[4];
                    for(Loss a:list)for(Loss b:list)if(a!=b && (a.y<b.y || (a.y==b.y && a.x<b.x))){
                        double d=Math.hypot(a.x-b.x,a.y-b.y);
                        int k=0;
                        while(d>=edges[k+1])k++;
                        int lag=Math.abs(a.time-b.time);
                        total++;freq[k]++;c.opportunities[k]++;
                        if(lag==0){c.sync[k]++;same++;}
                        if(lag==1)c.lag[k][1]++;
                    }
                    if(total>0) for(int i=0;i<4;i++)c.conditional[i]+=(double)freq[i]*same/total;
                }
            }
            for(int k=0;k<4;k++)dst.append(fmt("%d,%s,%d,%d,%d,%d,%.8f,%.8f,%d,%.8f,%d,%d,%d%n",
                cut,m<3?Integer.toString(m):(m==3?"all":"skip_first_windows"),edges[k],edges[k+1],
                c.opportunities[k],c.sync[k],c.opportunities[k]/25.,c.conditional[k],
                c.lag[k][1],c.opportunities[k]*48./625.,maxMovie,maxTime,maxCount));
        }
    }
    private static void save(String name,StringBuilder s)throws IOException {
        Files.writeString(Path.of("results","atom_"+name+".csv"),s);
    }
    private static String fmt(String spec,Object... args){return String.format(Locale.ROOT,spec,args);}
    public static void run() throws IOException{
        Files.createDirectories(Path.of("results"));
        List<String> raw=Files.readAllLines(Path.of("data/atom_dips.csv"));
        var audit=new StringBuilder("cut_percent,movie,sites,early,eligible,dim_before_event,isolated,late,unconfirmed,losses\n");
        var lags=new StringBuilder("band,abs_lag,observed,uniform_expected,ratio\n");
        var result=new StringBuilder("cut_percent,width,movie,band,pair_trials,same_frame,uniform_expected,uniform_z,shuffle_expected\n");
        var tests=new StringBuilder("band,null_model,observed,expected,sim_mean,sim_sd,sim_q025,sim_q975,p_upper,p_lower,draws,seed\n");
        var profile=new StringBuilder("cut_percent,movie,lower_px,upper_px,pair_trials,same_frame,uniform_expected,shuffle_expected,lag1,lag1_expected,max_movie,max_frame,max_count\n");
        for(int cut:new int[]{25,35,45}){
            Audit[] a={new Audit(),new Audit(),new Audit()};
            var events=new ArrayList<Loss>();
            for(int i=1;i<raw.size();i++){
                String[] r=raw.get(i).split(",",-1);
                int m=Integer.parseInt(r[0]);
                if(a[m].sites!=Integer.parseInt(r[1])) throw new IllegalStateException("Site index");
                a[m].scan(events,m,Integer.parseInt(r[2]),Integer.parseInt(r[3]),r[4+(cut-25)/10]);
            }
            for(int m=0;m<3;m++)audit.append(a[m].row(cut,m));
            profile(profile,events,cut);
            for(int width:new int[]{13,25,75}){
                List<Block> blocks=new ArrayList<>();
                Counts pooled=new Counts();
                for(int m=0;m<=3;m++){
                    Counts c=new Counts();
                    if(m==3)c=pooled;
                    else{
                        for(int start=FIRST;start<STOP;start+=width){
                            List<Loss> eligible=new ArrayList<>();
                            for(var e:events)if(e.movie==m && e.time>=start && e.time<start+width)eligible.add(e);
                            if(eligible.size()<2)continue;
                            var b=new Block(eligible);blocks.add(b);c.add(b);
                        }
                        pooled.add(c);
                    }
                    for(int k=0;k<4;k++){
                        double mu=(double)c.opportunities[k]/width;
                        double z=(c.sync[k]-mu)/Math.sqrt(mu*(1-1./width));
                        result.append(fmt("%d,%d,%s,%s,%d,%d,%.8f,%.8f,%.8f%n",
                            cut,width,m==3?"all":Integer.toString(m),BANDS[k],c.opportunities[k],c.sync[k],mu,z,c.conditional[k]));
                    }
                }
                if(cut!=35 || width!=25)continue;
                for(int k=0;k<4;k++)for(int dt=0;dt<=8;dt++){
                    double mu=pooled.opportunities[k]*(dt==0?1./width:2.*(width-dt)/(width*width));
                    lags.append(fmt("%s,%d,%d,%.8f,%.8f%n",BANDS[k],dt,pooled.lag[k][dt],mu,pooled.lag[k][dt]/mu));
                }
                var rng=new SplittableRandom(SEED);
                int[][][] sims=new int[2][4][DRAWS];
                for(int i=0;i<DRAWS;i++){
                    int[] t=new int[4], s=new int[4];
                    for(var b:blocks)b.simulate(rng,width,t,s);
                    if(s[0]!=pooled.sync[0])throw new IllegalStateException("Lost a coincidence");
                    for(int k=0;k<4;k++){sims[0][k][i]=t[k];sims[1][k][i]=s[k];}
                }
                for(int model=0;model<2;model++)for(int k=model;k<4;k++){
                    int obs=pooled.sync[k],ge=0,le=0;
                    double sum=0,sq=0;
                    int[] sim=sims[model][k];
                    for(int v:sim){if(v>=obs)ge++;if(v<=obs)le++;sum+=v;sq+=(double)v*v;}
                    Arrays.sort(sim);
                    double mu=model==0?(double)pooled.opportunities[k]/width:pooled.conditional[k];
                    tests.append(fmt("%s,%s,%d,%.8f,%.8f,%.8f,%d,%d,%.8f,%.8f,%d,%d%n",
                         BANDS[k],model==0?"uniform":"shuffle",obs,mu,sum/DRAWS,
                         Math.sqrt((sq-sum*sum/DRAWS)/(DRAWS-1)),sim[DRAWS/40],sim[39*DRAWS/40],
                         (ge+1.)/(DRAWS+1),(le+1.)/(DRAWS+1),DRAWS,SEED));
                }
            }
        }
        save("profile",profile);
        save("audit",audit);save("lags",lags);save("bands",result);save("tests",tests);
    }
    public static void main(String[] args)throws IOException{run();}
}
