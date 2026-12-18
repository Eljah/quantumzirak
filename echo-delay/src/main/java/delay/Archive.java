package delay;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class Archive {
    static final int W=121;
    static final String[] CASES={"real","all_lines","wide_mask","sky15","sky05","earth15"};
    record Epoch(int gps,String date,int blocks,double[][] data) {
        int center() { return gps+128; }
        int page(int mode,int p,int seconds) {
            if(mode!=0 && seconds!=0) throw new IllegalArgumentException("controls have no second shifts");
            return (mode==0 ? 30*p+seconds : p)*W;
        }
        double at(int mode,int p,int seconds,double lag) {
            int i=(int)Math.floor(lag);
            int a=page(mode,p,seconds)+60+i;
            double z=data[mode][a];
            if (lag==i) return z;
            return z+(lag-i)*(data[mode][a+1]-z);
        }
    }
    static List<Epoch> read(boolean test,boolean fresh,boolean repeat) throws IOException {
        int width=repeat?2:W;
        String dir=repeat?"data/repeat_":fresh?"data/fresh_":"data/";
        int modes=fresh?2:CASES.length;
        List<Epoch> list=new ArrayList<>();
        try(RandomAccessFile in=new RandomAccessFile(dir+"lag.bin","r");
            RandomAccessFile other=new RandomAccessFile(dir+"controls.bin","r")) {
            int k=0;
            for(String row:Files.readAllLines(Path.of(dir+"epochs.csv")).stream().skip(1).toList()) {
                String[] f=row.split(",");
                int gps=Integer.parseInt(f[0]), n=Integer.parseInt(f[2]);
                if (gps%256!=0 || n<1 || n>8 || n!=f[3].split("\\|").length) throw new IOException(row);
                boolean later=f[1].equals("2019-04-05") || f[1].equals("2019-04-06");
                if (repeat) later=f[1].equals("2019-04-07") || f[1].equals("2019-04-08");
                if(fresh!=later) throw new IOException("wrong date");
                boolean hold=fresh || f[1].equals("2019-04-04");
                if (!hold && !f[1].equals("2019-04-01") && !f[1].equals("2019-04-03")) throw new IOException(row);
                if (hold==test) {
                    double[][] profiles=new double[modes][];
                    in.seek(k*3L*30*width*4);
                    other.seek(k*3L*(modes-1)*width*4);
                    for (int m=0;m<profiles.length;m++) {
                        int count=(m==0 ? 30:1)*3*width;
                        var buffer=java.nio.ByteBuffer.allocate(4*count);
                        (m==0?in:other).readFully(buffer.array());
                        profiles[m]=new double[count/width*W];
                        if (repeat) Arrays.fill(profiles[m],Double.NaN);
                        int[] first={58,81,82};
                        for(int j=0;j<count;j++) {
                            double v=buffer.getFloat();
                            if(!Double.isFinite(v)||Math.abs(v)>n) throw new IOException("profile");
                            int offset=repeat ? (j/2)*W+first[j/(count/3)]+(j%2):j;
                            profiles[m][offset]=v;
                        }
                    }
                    list.add(new Epoch(gps,f[1],n,profiles));
                }
                k++;
            }
            if(in.length()!=k*3L*30*width*4 || other.length()!=k*3L*(modes-1)*width*4) throw new IOException("size");
        }
        return list;
    }
    static int count(List<Epoch> list) {return list.stream().mapToInt(Epoch::blocks).sum();}
}
