package recheck;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.regex.*;
import java.util.zip.*;

/**
 * Offline import of measured XEB outcomes and the ideal amplitudes supplied for them.
 * Usage: java ExtractXeb.java H2.zip data
 * Source: https://github.com/Quantinuum/random-circuit-sampling
 * The subset JSON reader is specific to this pinned data release. Rejects unknown syntax.
 */
public final class ExtractXeb {
    static final String REV="b108bb9555ad01520f6543c10aee4e477f218fa4";
    static final Pattern PATH=Pattern.compile("[^/]+/amplitudes/(N40_verification|N_scan_depth12)/N(\\d+)_d(\\d+)_XEB/N(\\d+)_d(\\d+)_r(\\d+)_XEB_amplitudes\\.json");
    static final String KEY="\"\\(([01](?:, [01])*)\\)\"\\s*:\\s*";
    static final String NUM="(?:[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)";
    static final Pattern COUNT=Pattern.compile(KEY+"([0-9]+)");
    static final Pattern AMP=Pattern.compile(KEY+"\"\\(([+-]?"+NUM+")([+-]"+NUM+")j\\)\"");
    static final Pattern ZZ=Pattern.compile("RZZ\\(0\\.5\\*pi\\) q\\[([0-9]+)\\],q\\[([0-9]+)\\];");
    record Circuit(String series,int n,int d,int id) {}
    static final class Stats {
        int circuits, shots;
        double sumX,sumLogX,min=Double.POSITIVE_INFINITY,max=0;
        void add(int m,double x) {
            shots+=m; sumX+=m*x; sumLogX+=m*Math.log(x);
            min=Math.min(min,x); max=Math.max(max,x);
        }
    }
    static void require(boolean ok,String reason) throws IOException{
        if(!ok) throw new IOException(reason);
    }
    static String read(ZipFile z,String path)throws IOException{
        var e=z.getEntry(path);
        require(e!=null,"Missing "+path);
        try(var in=z.getInputStream(e)){return new String(in.readAllBytes(), StandardCharsets.UTF_8);}
    }
    // Parse the original tuple key, leftmost character = q[0], according to pytket ILO.
    static Map<String,String[]> parse(String raw,Pattern p,int n)throws IOException{
        raw=raw.strip();
        require(raw.startsWith("{")&&raw.endsWith("}"),"Object required");
        Matcher m=p.matcher(raw);int start=1; Map<String,String[]> out=new TreeMap<>();
        while(m.find()){
            require(raw.substring(start,m.start()).strip().equals(out.isEmpty()?"":","),"Unexpected JSON syntax");
            String key=m.group(1).replace(", ","");
            require(key.length()==n,"Wrong key width");
            String[] v=new String[m.groupCount()-1];
            for(int i=0;i<v.length;i++)v[i]=m.group(i+2);
            require(out.put(key,v)==null,"Duplicate key");start=m.end();
        }
        require(!out.isEmpty()&&raw.substring(start,raw.length()-1).isBlank(),"Incomplete JSON");
        return out;
    }
    static String graph(String qasm,int n,int d)throws IOException{
        // Canonicalize unordered pairs and within-layer order, retaining layer order.
        StringBuilder sb=new StringBuilder(n+":"+d+":"); int gates=0;
        Matcher m=ZZ.matcher(qasm); List<Integer> layer=new ArrayList<>();boolean[] used=new boolean[n];
        while(m.find()){
            int a=Integer.parseInt(m.group(1)), b=Integer.parseInt(m.group(2));
            require(a<n&&b<n&&a!=b&&!used[a]&&!used[b],"Bad matching");
            used[a]=used[b]=true;layer.add(n*Math.min(a,b)+Math.max(a,b));gates++;
            if(layer.size()==n/2){
                Collections.sort(layer);sb.append(layer);layer.clear();Arrays.fill(used,false);
            }
        }
        require(gates==n*d/2&&qasm.lines().filter(x->x.startsWith("RZZ")).count()==gates,"Unexpected RZZ layout");
        for(int i=0;i<n;i++)require(qasm.contains("measure q["+i+"] -> c["+i+"];"),"Unexpected readout");
        return sb.toString();
    }
    static String sha(String s) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(s.getBytes(StandardCharsets.UTF_8)));
    }
    public static void main(String[] args)throws Exception{
        if(args.length!=2)throw new IllegalArgumentException("Usage: java ExtractXeb.java H2.zip data");
        Locale.setDefault(Locale.ROOT);
        Path out=Files.createDirectories(Path.of(args[1])).resolve("observed.csv");
        Set<String> qasmIds=new HashSet<>(),wordIds=new HashSet<>(),ampIds=new HashSet<>();
        Map<String,Circuit> layout=new HashMap<>();
        Map<String,Stats> stats=new TreeMap<>();
        StringBuilder csv=new StringBuilder("series,n,d,id,bitstring,shots,real,imag,probability,x\n");
        try(ZipFile z=new ZipFile(args[0])){
            require(REV.equals(z.getComment()),"Expected ZIP of Git commit "+REV);
            var names=new TreeMap<Circuit,String>(Comparator.comparing(Circuit::series).thenComparingInt(Circuit::n)
                    .thenComparingInt(Circuit::d).thenComparingInt(Circuit::id));
            for(var file:Collections.list(z.entries())){
                String path=file.getName(); if(!path.endsWith("_XEB_amplitudes.json"))continue;
                Matcher m=PATH.matcher(path);require(m.matches(),"Unknown amplitude path "+path);
                require(m.group(2).equals(m.group(4))&&m.group(3).equals(m.group(5)),"Inconsistent path");
                var key=new Circuit(m.group(1),Integer.parseInt(m.group(2)),Integer.parseInt(m.group(3)),Integer.parseInt(m.group(6)));
                require(key.id>=1&&key.id<=50&&names.put(key,path)==null,"Duplicate or unexpected id");
            }
            require(names.size()==550,"Expected 550 circuits with amplitudes");
            for(var item:names.entrySet()){
                Circuit c=item.getKey();String amp=item.getValue();
                String count=amp.replace("/amplitudes/","/results/").replace("_amplitudes.json","_counts.json");
                String qasm=read(z,amp.replace("/amplitudes/","/circuits/").replace("_amplitudes.json",".qasm"));
                var a=parse(read(z,amp),AMP,c.n);var y=parse(read(z,count),COUNT,c.n);
                require(a.keySet().equals(y.keySet()),"Unmatched counts and amplitudes in "+amp);
                require(qasmIds.add(sha(qasm))&&wordIds.add(sha(String.join(",",y.keySet()))),"Repeated file or outcome set");
                var prev=layout.putIfAbsent(sha(graph(qasm,c.n,c.d)),c);
                if(prev!=null)require(c.n==40&&c.d==12&&prev.id==c.id&&!prev.series.equals(c.series),"Unexpected repeated geometry");
                var group=String.format("%s N%02d d%02d",c.series,c.n,c.d);
                Stats s=stats.computeIfAbsent(group,k->new Stats());s.circuits++;
                int shots=0;StringBuilder fingerprint=new StringBuilder();
                for(String bits:y.keySet()){
                    int m=Integer.parseInt(y.get(bits)[0]);require(m>0,"Nonpositive count");shots+=m;
                    String[] vals=a.get(bits);
                    double re=Double.parseDouble(vals[0]),im=Double.parseDouble(vals[1]);
                    double p=re*re+im*im,x=Math.scalb(p,c.n);
                    require(p>0&&p<=1,"Invalid probability");s.add(m,x);
                    fingerprint.append(re).append(',').append(im).append(';');
                    csv.append(c.series).append(',').append(c.n).append(',').append(c.d).append(',').append(c.id)
                       .append(',').append(bits).append(',').append(m).append(',').append(re).append(',').append(im)
                       .append(',').append(p).append(',').append(x).append('\n');
                }
                require(ampIds.add(sha(fingerprint.toString())),"Duplicate amplitude set");
                require(shots==20&&y.size()==20,"Unexpected sample size in "+amp);
            }
        }
        require(stats.size()==11&&layout.size()==500,"Unexpected coverage");
        for(var item:stats.entrySet()){
            var a=item.getValue();require(a.circuits==50&&a.shots==1000,"Incomplete group");
            System.out.printf("%s: shots=%d XEB=%.9f logXEB=%.9f min_x=%.8g max_x=%.8g%n",item.getKey(),
                 a.shots,a.sumX/a.shots-1,a.sumLogX/a.shots+0.5772156649015329,a.min,a.max);
        }
        Files.writeString(out,csv,StandardCharsets.UTF_8);
        System.out.printf("%d unique circuits, %d geometries, %d different sets of outcomes. SHA-256 %s%n",
                qasmIds.size(),layout.size(),wordIds.size(),sha(csv.toString()));
    }
}
