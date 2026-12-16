package sync;

import java.io.*;
import java.nio.file.*;
import java.time.*;
import java.util.*;
import java.util.zip.*;
import static java.lang.Math.*;
import static sync.Study.*;

/** The data product contains cross-products of regional sums only. */
public final class Network {
    static final String[] DAYS={"2010-06-01","2024-01-01"};
    static final String[] HASH={
        "72ac6ac970a4c6b0519021e13b58679d9e1865e188759730871740e696044f36",
        "ac689a464a8f56949bf37d86741bff512da15e370893c474402977f65f341729"};
    static final String[] TEST={"count","power","persistence"};
    static final int WINDOWS=96, WIDTH=900, DRAWS=99999;
    static final Path CACHE=Path.of("data/network.bin");
    record Site(String id, String group, double lat, double lon, boolean moved) {
        double distance(Site b){
            double h=pow(sin(toRadians(lat-b.lat)/2),2)+cos(toRadians(lat))*cos(toRadians(b.lat))
                     *pow(sin(toRadians(lon-b.lon)/2),2);
            return 12742*asin(sqrt(h));
        }
    }
    static List<Site> sites(String d)throws Exception {
        List<Site> sites=new ArrayList<>();
        for(String line:Files.readAllLines(Path.of("data/sites.csv"))){
            String[] v=line.split(",");
            if(v[0].equals(d)) sites.add(new Site(v[1],v[2],v[3].isEmpty()?0:Double.parseDouble(v[3]),
                v[4].isEmpty()?0:Double.parseDouble(v[4]),v[6].equals("moved")));
        }
        return sites;
    }
    static double[] series(int[] v,int start,int k){
        double[] x=new double[k==2?WIDTH-1:WIDTH];
        double mean=0,ss=0;
        for(int t=0;t<x.length;t++){
            int a=v[start+t]-100;
            x[t]=switch(k){case 0->a;case 1->a*a;default->a*(v[start+t+1]-100);};
            mean+=x[t];
        }
        mean/=x.length;
        for(int t=0;t<x.length;t++){x[t]-=mean;ss+=x[t]*x[t];}
        require(ss>0,"constant channel");
        double sd=sqrt(ss/x.length);
        for(int t=0;t<x.length;t++)x[t]/=sd;
        return x;
    }
    static double product(double[] w,double[] e,int shift){
        int n=w.length; double r=0;
        for(int t=0;t<n-shift;t++)r+=w[t]*e[t+shift];
        for(int t=n-shift;t<n;t++)r+=w[t]*e[t+shift-n];
        return r/n;
    }
    static void prepare(Path folder)throws Exception {
        try(var out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(CACHE)));
            var audit=writer("data/coverage.csv")){
            audit.println("day,station,valid_seconds,missing,invalid,complete_windows");
            for(int di=0;di<2;di++){
                String d=DAYS[di]; var sites=sites(d); int n=sites.size();
                Path p=folder.resolve("basketdata-"+d+".csv.gz"); verify(p,HASH[di]);
                int[][] raw=new int[n][86400];int[] miss=new int[n],bad=new int[n];
                try(var r=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(p)),java.nio.charset.StandardCharsets.US_ASCII))){
                    for(int i=0;i<8;i++){String s=r.readLine();if(i==3)require(s.startsWith("10,4,200,"),"not 200");}
                    String[] ids=r.readLine().split(",");
                    require(ids.length==n+3,"column count");
                    for(int j=0;j<n;j++)require(ids[j+3].equals(sites.get(j).id),"site ID");
                    long start=LocalDate.parse(d).toEpochDay()*86400;
                    for(int t=0;t<86400;t++){
                        String[] row=r.readLine().split(",",-1);
                        require(row.length==n+3&&row[0].equals("13")&&Long.parseLong(row[1])==start+t,"timestamp");
                        for(int j=0;j<n;j++){
                            if(row[j+3].isEmpty()){miss[j]++;continue;}
                            int a=Integer.parseInt(row[j+3]);
                            if(a<55||a>145)bad[j]++; else raw[j][t]=a;
                        }
                    }
                    require(r.readLine()==null,"extra data");
                }
                boolean[][] good=new boolean[n][WINDOWS];
                for(int i=0;i<n;i++){
                    int complete=0;
                    for(int b=0;b<WINDOWS;b++){
                        boolean ok=true;
                        for(int t=0;t<WIDTH;t++)if(raw[i][WIDTH*b+t]==0){ok=false;break;}
                        good[i][b]=ok; if(ok)complete++;
                    }
                    audit.printf("%s,%s,%d,%d,%d,%d\n",d,sites.get(i).id,86400-miss[i]-bad[i],miss[i],bad[i],complete);
                }
                for(int k=0;k<3;k++)for(int b=0;b<WINDOWS;b++){
                    int m=k==2?899:900;
                    double[] w=new double[m],e=new double[m],safeW=new double[m];
                    int nw=0,ne=0,ns=0;
                    for(int i=0;i<n;i++){
                        Site s=sites.get(i);
                        if(!good[i][b]||s.group.equals("-"))continue;
                        boolean west=s.group.equals("W");
                        if(west)nw++;else ne++;
                        if(west&&!s.moved)ns++;
                        double[] z=series(raw[i],WIDTH*b,k);
                        for(int t=0;t<m;t++){
                            if(west){w[t]+=z[t];if(!s.moved)safeW[t]+=z[t];}
                            else e[t]+=z[t];
                        }
                    }
                    require(ne*ns>0,"empty region");
                    out.writeInt(nw);out.writeInt(ne);out.writeInt(ns);
                    out.writeDouble(product(safeW,e,0));
                    out.writeDouble(product(w,e,0));
                    for(int lag=1;lag<m;lag++)out.writeFloat((float)product(w,e,lag));
                }
            }
        }
    }
    static void run()throws Exception {
        try(var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(CACHE)));
            var summary=writer("results/network.csv"); var controls=writer("results/shifts.csv");
            var blocks=writer("results/windows.csv")){
            summary.println("day,feature,west,east,min_km,max_km,pair_windows,pair_seconds,r,se_15min,lo95,hi95,se_hour,first_half,second_half,exclude_moves,seed,draws,extreme,p_shift,p_x6,p_x12");
            controls.println("day,feature,lag_seconds,r");
            blocks.println("day,feature,utc_minute,west,east,r,r_exclude_moves");
            for(int di=0;di<2;di++){
                var sites=sites(DAYS[di]); double near=Double.POSITIVE_INFINITY,far=0;
                var west=sites.stream().filter(s->s.group.equals("W")).toList();
                var east=sites.stream().filter(s->s.group.equals("E")).toList();
                for(Site w:west)for(Site e:east){double km=w.distance(e);near=min(near,km);far=max(far,km);}
                for(int k=0;k<3;k++){
                    int m=k==2?899:900;
                    double[][] shift=new double[WINDOWS][m];
                    double total=0,clean=0,first=0;
                    int pairs=0,cleanPairs=0,firstPairs=0;int[] nb=new int[WINDOWS];
                    for(int b=0;b<WINDOWS;b++){
                        int nw=in.readInt(),ne=in.readInt(),ns=in.readInt();
                        double stable=in.readDouble(),v=in.readDouble();
                        shift[b][0]=v;
                        for(int j=1;j<m;j++)shift[b][j]=in.readFloat();
                        nb[b]=nw*ne; pairs+=nb[b];cleanPairs+=ne*ns;
                        total+=v;clean+=stable;
                        if(b<48){first+=v;firstPairs+=nb[b];}
                        blocks.printf("%s,%s,%d,%d,%d,%.12g,%.12g\n",DAYS[di],TEST[k],b*15,nw,ne,v/nb[b],stable/(ns*ne));
                    }
                    double r=total/pairs,se=0,seH=0,hour=0;
                    for(int b=0;b<WINDOWS;b++){
                        double a=shift[b][0]-r*nb[b];se+=a*a;hour+=a;
                        if(b%4==3){seH+=hour*hour;hour=0;}
                    }
                    se=sqrt(se*96/95)/pairs;seH=sqrt(seH*24/23)/pairs;
                    int seed=777000+10*di+k; Random rng=new Random(seed);int extreme=0;
                    for(int j=0;j<DRAWS;j++){
                        double x=0;for(double[] window:shift)x+=window[rng.nextInt(m)];
                        if(abs(x)>=abs(total))extreme++;
                    }
                    double p=(extreme+1.0)/(DRAWS+1.0);
                    summary.printf("%s,%s,%d,%d,%.3f,%.3f,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%d,%d,%.7f,%.7f,%.7f\n",
                        DAYS[di],TEST[k],west.size(),east.size(),near,far,pairs,pairs*m,r,se,r-1.985*se,r+1.985*se,seH,first/firstPairs,
                        (total-first)/(pairs-firstPairs),clean/cleanPairs,seed,DRAWS,extreme,p,min(1,p*6),min(1,p*12));
                    for(int s=-m/2;s<=(m-1)/2;s++){
                        double z=0;for(double[] window:shift)z+=window[Math.floorMod(s,m)];
                        controls.printf("%s,%s,%d,%.12g\n",DAYS[di],TEST[k],s,z/pairs);
                    }
                }
            }
            require(in.read()==-1,"trailing network data");
        }
    }
}
