package recheck;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.zip.*;
import static java.nio.charset.StandardCharsets.US_ASCII;

/** Import only known files identified by SHA-256. All outputs are deterministic.
 * HDF5 offsets refer to contiguous arrays in the exact NIST file, checked in
 * advance with h5py. An incompatible file cannot silently change the layout.
 */
public class ExtractTime {
    static final int N=1<<22, BLOCK=4096;
    static final int[] START={0,1<<24};
    static final String ETH="2d39d1b6898480d3de0134e2d55ac3faee87af32c8db5bc6fdf6fa6997296909";
    static final String NIST="94af31f6f8cadda9ed21fdf1adb7d6154a05a33bba551c11619e5df70b800f06";
    static final String LASER="ce6b21c1355133ebd074492c95a14e3e0cf2f15841ed339568a857a72e53dfe6";
    static final int SIZE=107109596;
    static void check(boolean ok,String m){if(!ok)throw new IllegalArgumentException(m);}
    static void verify(Path p,String digest)throws Exception{
        var md=MessageDigest.getInstance("SHA-256");
        try(var in=new DigestInputStream(new BufferedInputStream(Files.newInputStream(p)),md)){
            in.transferTo(OutputStream.nullOutputStream());
        }
        check(HexFormat.of().formatHex(md.digest()).equals(digest),"Unexpected input SHA256: "+p);
    }
    static void eth(Path p,Path dest)throws Exception{
        verify(p,ETH);
        try(var z=new ZipFile(p.toFile());
            var in=new BufferedReader(new InputStreamReader(z.getInputStream(z.getEntry("ETH_repo_upload/main_dataset_all_events.txt")),US_ASCII))){
            in.readLine();in.readLine();in.readLine();byte[] data=new byte[1<<19];int n=0;
            for(String s;(s=in.readLine())!=null;){
                var r=s.split(", ");check(r.length==4,"ETH columns");
                int a=Integer.parseInt(r[0]),x=Integer.parseInt(r[1]),b=Integer.parseInt(r[2]),y=Integer.parseInt(r[3]);
                check((a>>1)==0&&(b>>1)==0&&x*x==1&&y*y==1,"values");
                int value=a*8+b*4+(x>0?2:0)+(y>0?1:0);
                data[n/2]|=(byte)(value<<(n%2==0?4:0));n++;
            }
            check(n==(1<<20),"ETH sample size");
            Files.write(dest.resolve("eth.bin"),data);
        }
    }
    static void vcsel(Path p,Path dest)throws Exception{
        verify(p,LASER);
        try(var z=new ZipFile(p.toFile())){
            for(String part:List.of("head","tail"))for(String state:List.of("raw","post")){
                String name="VCSEL_"+state+"_"+part;
                var e=z.stream().filter(a->a.getName().endsWith("/data/"+name+".txt.gz")).findFirst().orElseThrow();
                try(var in=new GZIPInputStream(z.getInputStream(e),65536)){
                    byte[] buf=new byte[1<<16],seq=new byte[N/8];
                    int expected=state.equals("post")?67108864:part.equals("head")?44739243:44739242;
                    int skip=part.equals("tail")?expected-N:0,k=0;
                    for(int n;(n=in.read(buf))>=0;)for(int i=0;i<n;i++){
                        int c=buf[i];if(c==13||c==10)continue;
                        check(c==48||c==49,"nonbinary");
                        int j=k++-skip;
                        if(j>=0&&j<N)seq[j/8]|=(byte)((c-48)<<(7-j%8));
                    }
                    check(k==expected,"length");
                    Files.write(dest.resolve(name+".bin"),seq);
                }
            }
        }
    }
    static void nist(Path p,Path dest)throws Exception{
        verify(p,NIST);
        try(var in=new RandomAccessFile(p.toFile(),"r");
            var out=new DataOutputStream(new GZIPOutputStream(Files.newOutputStream(dest.resolve("nist-clicks.bin.gz"))))){
            var data=in.getChannel().map(java.nio.channels.FileChannel.MapMode.READ_ONLY,0,in.length()).order(ByteOrder.LITTLE_ENDIAN);
            check(data.getInt(0)==0x46444889,"HDF5");
            // First row of badSyncInfo for each site. Omit whole blocks touched
            // by a jump and its return, with one additional block on both sides.
            BitSet bad=new BitSet();
            for(int[] site:new int[][]{{4144,10},{3888,8}}){
                for(int k=0;k<site[1];k+=2){
                    int a=(int)data.getLong(site[0]+8*k),b=(int)data.getLong(site[0]+8*k+8);
                    check(a>0&&b>=a&&b<SIZE,"sync range");
                    bad.set(a/BLOCK-1,b/BLOCK+2);
                }
            }
            for(int start:START){
                byte[] seq=new byte[N/4];
                for(int j=0;j<N;j++){
                    int a=data.get(364733344+start+j)-1,b=data.get(8880+start+j)-1;
                    check(!bad.get((j+start)/BLOCK)&&(a>>1)==0&&(b>>1)==0,"setting");
                    seq[j/4]|=(byte)((2*a+b)<<(6-2*(j%4)));
                }
                Files.write(dest.resolve("nist-"+start+".bin"),seq);
            }
            // Record only nonempty trials, retaining block IDs and local order.
            int total=0;long left=0,right=0,together=0,match=0;
            for(int b=0;b<SIZE/BLOCK;b++)if(!bad.get(b)){
                out.writeInt(b);total++;
                for(int j=0;j<BLOCK;j++){
                    int i=b*BLOCK+j,l=data.getShort(522683540+i*2)&65535,r=data.getShort(150512104+i*2)&65535;
                    if((l|r)==0)continue;
                    if(l!=0)left++;if(r!=0)right++;if((l&r)!=0)match++;if(l!=0&&r!=0)together++;
                    out.writeShort(j*8+(l!=0?4:0)+(r!=0?2:0)+((l&r)!=0?1:0));
                }
                out.writeShort(65535);
            }
            System.out.println("NIST blocks="+total+" A/B/both/same="+left+"/"+right+"/"+together+"/"+match);
        }
    }
    public static void main(String[] args)throws Exception{
        if(args.length!=4)throw new IllegalArgumentException("ExtractTime eth.zip nist.hdf5 vcsel.zip data");
        Path out=Files.createDirectories(Path.of(args[3]));
        eth(Path.of(args[0]),out);nist(Path.of(args[1]),out);vcsel(Path.of(args[2]),out);
    }
}
