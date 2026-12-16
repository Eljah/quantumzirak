package recheck;

import java.nio.file.*;
import java.io.*;
import java.util.*;
import java.util.zip.*;
import java.util.regex.*;
import java.nio.charset.StandardCharsets;

/** Extract mismatched qubit positions from Quantinuum/random-circuit-sampling, commit b108bb9555ad01520f6543c10aee4e477f218fa4. */
public class PrepareH2 {
    private static final Pattern PATH=Pattern.compile(".*/results/(N56_depths|N40_verification|N_scan_depth12)/N(\\d+)_d(\\d+)_MB/N(\\d+)_d(\\d+)_r(\\d+)_MB_counts.json");
    private static final Pattern COUNT=Pattern.compile("\"\\(([01, ]+)\\)\"\\s*:\\s*(\\d+)");
    private static final Pattern GATE=Pattern.compile("RZZ\\(0\\.5\\*pi\\) q\\[(\\d+)\\],q\\[(\\d+)\\];");
    private static String edges(ZipFile zip,String countPath,int n,int d)throws IOException{
        String path=countPath.replace("/results/","/circuits/").replace("_counts.json",".qasm");
        String circuit=read(zip,path);
        for(int j=0;j<n;j++)if(!circuit.contains("measure q["+j+"] -> c["+j+"];"))throw new IOException(path);
        StringJoiner ids=new StringJoiner(" ");
        Matcher pairs=GATE.matcher(circuit);
        int gates=0;
        int[][] partner=new int[d][n];
        for(int[] r:partner)Arrays.fill(r,-1);
        while(pairs.find()){
            int a=Integer.parseInt(pairs.group(1)),b=Integer.parseInt(pairs.group(2));
            int layer=gates/(n/2);
            if(a>=n||b>=n||a==b||layer>=d||partner[layer][a]!=-1||partner[layer][b]!=-1)
                throw new IOException("Not a perfect matching in "+path);
            partner[layer][a]=b; partner[layer][b]=a;
            ids.add(Integer.toString(a));ids.add(Integer.toString(b));
            gates++;
        }
        if(gates!=d*(n/2)||circuit.lines().filter(s->s.startsWith("RZZ")).count()!=gates)
            throw new IOException("Wrong gate count in "+path);
        for(int layer=0;layer<d/2;layer++)if(!Arrays.equals(partner[layer],partner[d-1-layer]))
            throw new IOException("Not a mirror in "+path);
        return ids.toString();
    }
    private static String read(ZipFile zip,String name)throws IOException{
        try(var in=zip.getInputStream(zip.getEntry(name))){return new String(in.readAllBytes(),StandardCharsets.UTF_8);}
    }
    public static void main(String[] args)throws Exception{
        if(args.length!=2)throw new IllegalArgumentException("Usage: java PrepareH2.java H2.zip data");
        var out=Files.createDirectories(Path.of(args[1]));
        try(var zip=new ZipFile(args[0])){
            if(!"b108bb9555ad01520f6543c10aee4e477f218fa4".equals(zip.getComment()))throw new IOException("Wrong Git commit");
            TreeMap<String,String> rows=new TreeMap<>(), graph=new TreeMap<>();
            for(var entry:Collections.list(zip.entries())){
                String path=entry.getName();
                Matcher match=PATH.matcher(path);
                if(!match.matches())continue;
                int n=Integer.parseInt(match.group(2)),d=Integer.parseInt(match.group(3)),circuit=Integer.parseInt(match.group(6));
                String group=match.group(1);
                String ideal=read(zip,path.replace("_counts.json","_ideal_bitstring.json")).replaceAll("[^01]","");
                if (ideal.length()!=n||!match.group(2).equals(match.group(4))||!match.group(3).equals(match.group(5)))throw new IOException(path);
                String json=read(zip,path);
                Matcher counts=COUNT.matcher(json);
                List<Long> distances=new ArrayList<>();
                while(counts.find()){
                    String bits=counts.group(1).replaceAll("[^01]","");
                    if(bits.length()!=n) throw new IOException(path);
                    int r=Integer.parseInt(counts.group(2));long dist=0;
                    for(int i=0;i<n;i++)if(bits.charAt(i)!=ideal.charAt(i))dist|=1L<<i;
                    for(int i=0;i<r;i++)distances.add(dist);
                }
                if(!counts.replaceAll("").replaceAll("[{},\\s]","").isEmpty()||distances.isEmpty())throw new IOException(path);
                Collections.sort(distances); // Count dictionaries contain no shot order.
                StringJoiner values=new StringJoiner(" ");
                for(long k:distances)values.add(Long.toHexString(k));
                String key=String.format(Locale.ROOT,"%s_%03d_%03d_%03d",group,n,d,circuit);
                String prefix=group+","+n+","+d+","+circuit+",";
                rows.put(key,prefix+values);
                graph.put(key,prefix+edges(zip,path,n,d));
            }
            if(rows.size()!=1050) throw new IOException("Incomplete archive, got "+rows.size());
            try(var w=Files.newBufferedWriter(out.resolve("h2_edges.csv"))){
                w.write("group,qubits,depth,circuit,edges\n");
                for(String row:graph.values())w.write(row+"\n");
            }
            try(var w=Files.newBufferedWriter(out.resolve("masks.csv"))){
                w.write("group,qubits,depth,circuit,xor_masks_hex\n");
                for(String row:rows.values())w.write(row+"\n");
            }
        }
    }
}
