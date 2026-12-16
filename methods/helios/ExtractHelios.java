// JDK 17+, no libraries. Run "java ExtractHelios.java source_directory output_directory".
// Reads only the data subset of the four specific files in Quantinuum/Helios-paper-data.
// No deserialization of executable objects. New-object opcodes denote inert data records.
import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.*;

public final class ExtractHelios {
    private final ArrayList<Object> stack = new ArrayList<>(), memo = new ArrayList<>();
    private static final Object MARK = new Object();
    private Object pop() { return stack.remove(stack.size()-1); }
    private void push(Object o) { stack.add(o); }
    private Object top() { return stack.get(stack.size()-1); }
    private List<Object> tuple(int n) {
        List<Object> v = stack.subList(stack.size()-n, stack.size());
        List<Object> t = new ArrayList<>(v); v.clear(); return t;
    }
    private List<Object> items() {
        int j = stack.lastIndexOf(MARK);
        if (j<0) throw new IllegalArgumentException("missing MARK");
        var t = tuple(stack.size()-1-j); pop(); return t;
    }
    @SuppressWarnings("unchecked")
    private static Map<Object,Object> map(Object a){ return (Map<Object,Object>)a; }
    @SuppressWarnings("unchecked")
    private static List<Object> list(Object a){ return (List<Object>)a; }
    private static int n(Object a){ return (Integer)a; }
    private static String str(Object a){ return (String)a; }

    private Map<Object,Object> read(Path dir, String file, String hash) throws Exception {
        byte[] data = Files.readAllBytes(dir.resolve(file));
        if (!HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data)).equals(hash))
            throw new IOException("Unexpected SHA-256 in " + file + ". Use the version from the instructions.");
        stack.clear(); memo.clear();
        try (var in = new DataInputStream(new ByteArrayInputStream(data))) {
            while (true) {
                int op = in.readUnsignedByte();
                switch (op) {
                    case 0x80 -> in.readUnsignedByte();        // PROTO
                    case 0x95 -> in.readLong();                // FRAME
                    case 0x94 -> memo.add(top());               // MEMOIZE
                    case 'h' -> push(memo.get(in.readUnsignedByte()));
                    case '(' -> push(MARK);
                    case 'K' -> push(in.readUnsignedByte());
                    case 'M' -> push(in.readUnsignedByte()+256*in.readUnsignedByte());
                    case 'G' -> push(in.readDouble());
                    case 0x8a -> push(in.readNBytes(in.readUnsignedByte())); // opaque UUID bytes
                    case 0x8c -> push(new String(in.readNBytes(in.readUnsignedByte()), StandardCharsets.UTF_8));
                    case 'N' -> push(null);
                    case 0x88,0x89 -> push(op==0x88);
                    case '}' -> push(new LinkedHashMap<>());
                    case ']' -> push(new ArrayList<>());
                    case ')' -> push(List.of());
                    case 't' -> push(items());
                    case 0x86,0x87 -> push(tuple(op-0x84));
                    case 'a' -> { Object v=pop();list(top()).add(v); }
                    case 'e' -> { var all=items();list(top()).addAll(all); }
                    case 'u' -> {
                        var pairs=items(); var target=map(top());
                        for (int i=0;i<pairs.size();i+=2) target.put(pairs.get(i),pairs.get(i+1));
                    }
                    case 0x93 -> {  // Class name as a string only. Do not load classes.
                        String label = str(pop()), module = str(pop());
                        String id=module+"."+label;
                        if (!id.equals("binary_RB.BinaryRB_Experiment") && !id.equals("uuid.UUID"))
                            throw new IOException("Unexpected record "+id);
                        push(id);
                    }
                    case 0x81 -> {pop();pop();push(new LinkedHashMap<>());}
                    case 'b' -> {Object fields=pop();map(top()).putAll(map(fields));}
                    case '.' -> { if(stack.size()!=1)throw new IOException("Stack");return map(pop()); }
                    default -> throw new IOException("Unsupported opcode " + op);
                }
            }
        }
    }
    private static String bits(Object o) {
        var s=new StringBuilder(98); for (Object i:list(o)) s.append(n(i));
        if(s.length()!=98)throw new IllegalStateException("Length");
        return s.toString();
    }
    private static PrintWriter open(Path out,String name,String header)throws IOException {
        var w=new PrintWriter(Files.newBufferedWriter(out.resolve(name+".csv"),StandardCharsets.UTF_8));
        w.print(header+"\r\n"); return w;
    }
    private void echo(Path dir,Path out)throws Exception{
        var data=read(dir,"rcs_mirror_results_full.p","7764d97ae3c26ce7382519007738a3fa2ac82661773fcefa3f97d2e68d7ee10d");
        var init=read(dir,"rcs_final_bitstrings_full.p","a0bb32841db51a88730b6d29e5c7b1f6fedc3be0b3d775b4086d4a53b578d9ff");
        int total=0;
        try (var agg=open(out,"helios_counts","depth,circuit,hits,shots,ideal_weight,sum_bit_errors");
             var all=open(out,"helios_shots","depth,circuit,shot,ideal,observed")) {
            for(int d=6;d<=26;d+=2)for(int k=1;k<=100;k++) {
                String target=bits(list(init.get(d)).get(k-1));
                int hits=0, errors=0,shots=0;
                for(Object shot:list(map(data.get(d)).get(k))) {
                    String s=bits(list(list(shot).get(0)).get(1));shots++;total++;
                    if (s.equals(target)) hits++;
                    for(int i=0;i<98;i++) if(s.charAt(i)!=target.charAt(i))errors++;
                    all.print(d+","+k+","+shots+","+target+","+s+"\r\n");
                }
                int weight=target.replace("0","").length();
                agg.print(d+","+k+","+hits+","+shots+","+weight+","+errors+"\r\n");
            }
            if(total!=17000||all.checkError()||agg.checkError())throw new IOException("echo output");
        }
    }
    private void costs(Path dir,Path out)throws Exception{
        var h=map(read(dir,"tn_contraction_cost_data.p","34799f77266b880ce576f00ec8f5e03607dadef69fcebcae13b008517227a614").get("helios"));
        try(var w=open(out,"helios_costs","depth,instance,log10costW30,log10costW49,log10costW54,log10costUnsliced")){
            for(int d=4;d<=26;d+=2)for(int i=1;i<=5;i++){
                w.print(d+","+i);
                for(Object z:new Object[]{30,49,54,"unsliced"})
                    w.print(","+Objects.requireNonNull(map(h.get(z)).get(List.of(98,d,i))));
                w.print("\r\n");
            }
            if(w.checkError())throw new IOException("costs output");
        }
    }
    private void binaryRB(Path dir,Path out)throws Exception{
        var rb=read(dir,"exp_N98_binary_RB_Helios-1_2026-02-02.p","18d412912a929494f237409bb39a648f4654d4069f356e9bca46539636926b4e");
        try (var w=open(out,"helios_rb","mcmr,depth,configuration,hits,shots,stabilizer_weight")){
            for(int m:new int[]{0,8,16})for(int d=2;d<=8;d+=2)for(int k=0;k<10;k++){
                var key=List.of(m,d,k);
                var raw=map(rb.get("stabilizers")).get(key);
                String st=m==0?str(raw):str(list(raw).get(0));
                String filter=(m==0 ? "" : str(list(raw).get(1)))+st.substring(1);
                int parity=st.charAt(0)=='-'?1:0, weight=0, hits=0, shots=0;
                for(int j=0;j<filter.length();j++)if("XYZ".indexOf(filter.charAt(j))>=0)weight++;
                for(var row:map(map(rb.get("results")).get(key)).entrySet()){
                    String s=str(row.getKey());int count=n(row.getValue()),v=0;
                    for(int j=0;j<filter.length();j++)if("XYZ".indexOf(filter.charAt(j))>=0&&s.charAt(j)=='1')v^=1;
                    shots+=count; if(v==parity)hits+=count;
                }
                double expected=(Double)list(map(map(rb.get("success_probs")).get(m)).get(d)).get(k);
                if(shots!=100||Math.abs(hits/(double)shots-expected)>1e-8)throw new IOException("Parity validation");
                w.print(m+","+d+","+k+","+hits+","+shots+","+weight+"\r\n");
            }
            if(w.checkError())throw new IOException("RB output");
        }
    }
    public static void main(String[] args)throws Exception{
        if(args.length!=2)throw new IllegalArgumentException("Usage: java ExtractHelios.java input_directory output_directory");
        Path dir=Path.of(args[0]),out=Files.createDirectories(Path.of(args[1]));
        var parser=new ExtractHelios();
        parser.echo(dir,out); parser.costs(dir,out); parser.binaryRB(dir,out);
        System.out.println("Extracted 17,000 mirror and 12,000 Clifford shots, plus 60 cost examples across 4 methods.");
    }
}
