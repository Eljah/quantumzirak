package sync;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import static java.lang.Math.*;
import static sync.Study.*;

/** A single follow-up endpoint on six further recordings. Only the four
 * referenced sections are read and their hashes are checked individually. */
public final class Follow {
    static final Path GROUPS=Path.of("data/follow_groups.csv");
    static final int B=4096;
    static ByteBuffer section(ByteBuffer f,int off,int size,String sha)throws Exception{
        ByteBuffer s=f.slice(off,size).order(ByteOrder.LITTLE_ENDIAN);
        var digest=MessageDigest.getInstance("SHA-256"); digest.update(s.duplicate());
        require(HexFormat.of().formatHex(digest.digest()).equals(sha),"section digest at "+off);
        return s;
    }
    static BitSet mark(ByteBuffer v,int n){
        int count=v.capacity()/8;
        var result=new BitSet();
        for(int i=0;i<count;i++){
            long a=v.getLong(8*i);
            require(a>=0&&a<n&&(i==0||v.getLong(8*i-8)<a),"sync index");
        }
        // A shared first mark in 23_55 and a single mark in 22_20 have no paired endpoint.
        if(count%2==1){
            int j=(int)v.getLong(0)/B;
            result.set(max(0,j-1),j+2);
        }
        for(int i=count%2;i<count;i+=2){
            int j=(int)v.getLong(i*8)/B,k=(int)v.getLong(i*8+8)/B;
            result.set(max(0,j-1),k+2);
        }
        return result;
    }
    static void prepare(Path folder)throws Exception{
        try(var out=writer(GROUPS.toString())){
            out.println("file,group,complete_blocks,sync_removed,nonbinary_removed,kept,n,a1,b1,equal,expected_numerator");
            for(String line:Files.readAllLines(Path.of("data/layout.csv")).subList(1,7)){
                String[] v=line.split(",");
                try(var file=new RandomAccessFile(folder.resolve(v[0]+".h5").toFile(),"r")){
                    var f=file.getChannel().map(java.nio.channels.FileChannel.MapMode.READ_ONLY,0,file.length());
                    int n=Integer.parseInt(v[2]);require(n==Integer.parseInt(v[6]),"unaligned");
                    var a=section(f,Integer.parseInt(v[3]),n,v[10]);
                    var b=section(f,Integer.parseInt(v[7]),n,v[12]);
                    var sa=section(f,Integer.parseInt(v[4]),8*Integer.parseInt(v[5]),v[11]);
                    var sb=section(f,Integer.parseInt(v[8]),8*Integer.parseInt(v[9]),v[13]);
                    var bad=mark(sa,n);bad.or(mark(sb,n));
                    for(int g=0;g*256<n/B;g++){
                        int end=min(n/B,(g+1)*256),ok=0,sync=0,invalid=0;
                        long ca=0,cb=0,match=0,numer=0;
                        for(int j=256*g;j<end;j++){
                            if(bad.get(j)){sync++;continue;}
                            int x=0,y=0,m=0; boolean valid=true;
                            for(int t=j*B;t<(j+1)*B;t++){
                                int l=a.get(t)-1,r=b.get(t)-1;
                                if((l|r)>>>1!=0){valid=false;break;}
                                x+=l;y+=r;if(l==r)m++;
                            }
                            if(valid){ok++;ca+=x;cb+=y;match+=m;numer+=x*y+(B-x)*(B-y);}
                            else invalid++;
                        }
                        out.printf("%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",v[0],g,end-256*g,sync,invalid,ok,ok*B,ca,cb,match,numer);
                    }
                }
            }
            require(!out.checkError(),"follow-up output");
        }
    }
    static void report(PrintWriter out,String name,List<Statistics.Data> rows,List<Statistics.Data> files){
        var d=Statistics.sum(rows);
        double p=d.score()/d.n(),se=Statistics.clusterError(rows,1),z=p/se;
        String extra=files.size()<2?"":String.format("%.8f",1e6*Statistics.clusterError(files,1));
        out.printf("%s,%d,%d,%d,%d,%d,%.6f,%.8f,%.8f,%.8f,%.8f,%.7f,%.10g,%s\n",
            name,rows.size(),d.n(),d.a(),d.b(),d.equal(),d.expectation(),1e6*p,1e6*se,1e6*(p-1.96*se),1e6*(p+1.96*se),z,Tables.p(z),extra);
    }
    static void run()throws Exception {
        var runs=new LinkedHashMap<String,List<Statistics.Data>>();
        try(var input=Files.newBufferedReader(GROUPS);var audit=writer("results/follow_audit.csv")){
            input.readLine();
            audit.println("file,blocks_total,sync_removed,nonbinary_removed,blocks_accepted");
            var counts=new LinkedHashMap<String,int[]>();
            for(String line;(line=input.readLine())!=null;){
                var v=line.split(","); var c=counts.computeIfAbsent(v[0],k->new int[4]);
                for(int i=0;i<4;i++)c[i]+=Integer.parseInt(v[2+i]);
                long n=Long.parseLong(v[6]);if(n==0)continue;
                var data=new Statistics.Data(n,Long.parseLong(v[7]),Long.parseLong(v[8]),Long.parseLong(v[9]),Long.parseLong(v[10]),B);
                runs.computeIfAbsent(v[0],k->new ArrayList<>()).add(data);
            }
            counts.forEach((s,v)->audit.printf("%s,%d,%d,%d,%d\n",s,v[0],v[1],v[2],v[3]));
        }
        require(runs.size()==6,"incomplete validation");
        try(var out=writer("results/follow.csv")){
            out.println("sample,groups,n,a1,b1,equal,expected,excess_per_million,se_per_million,lo95_ppm,hi95_ppm,z,p_two,se_between_runs_ppm");
            runs.forEach((k,rows)->report(out,k,rows,List.of()));
            for(String option:List.of("all","timing","xor","no_1945","even_marked_only")){
                List<Statistics.Data> rows=new ArrayList<>(),files=new ArrayList<>();
                for(var e:runs.entrySet()){
                    String name=e.getKey();boolean timing=Set.of("19_45","21_15","22_20").contains(name);
                    if((option.equals("timing")&&!timing)||(option.equals("xor")&&timing)||
                        (option.equals("no_1945")&&name.equals("19_45"))||
                        (option.equals("even_marked_only")&&!Set.of("00_25","02_31").contains(name)))continue;
                    rows.addAll(e.getValue());files.add(Statistics.sum(e.getValue()));
                }
                report(out,option,rows,files);
            }
        }
    }
}
