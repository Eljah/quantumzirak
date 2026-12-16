package recheck;
/** Recreate the tables whose inputs are bundled. Optionally reprocess the Penn ZIP as well. */
public final class AllTime {
    public static void main(String[] args) throws Exception {
        TimeSeries.main(new String[0]);
        Confirm.main(new String[0]);
        Parallel.main(new String[0]);
        Ibm.main(new String[0]);
        if(args.length==1) Penn.main(args);
        else System.out.println("Penn aggregates supplied. Pass penn.zip as argument to regenerate them. Optional Delft importer in DELFT.md.");
    }
}
