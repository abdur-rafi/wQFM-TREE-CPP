package src;

import java.io.FileWriter;
import java.io.IOException;
import java.io.PrintWriter;

import src.DSPerLevel.BookKeepingPerLevelDC;
import src.Taxon.DummyTaxon;
import src.Taxon.RealTaxon;

/**
 * Validation hook for the C++ port (tools/gdl). With -Dgdl.dump=FILE, writes the first -Dgdl.dumpmax=N (default 20)
 * subproblems that QFMDC.recurse visits, each with its initial bipartition, score and every gain:
 *
 *   P <index> <level>
 *   R <label> <side>                    one per real taxon, in book order
 *   D <side> <nested>                   one per dummy taxon, in book order; nested = {labels and nested {...}}
 *   S <score>
 *   GR <label> <gain of moving it from its side>
 *   GD <dummy index> <gain>
 *   E
 * With -Dgdl.trace=FILE, also writes L <level> <reals> <dummies> per subproblem, F <level> <pass> per FM pass and
 * M <R|D> <index> <gain> per FM move.
 */
public class GdlDump {
    private static PrintWriter out, trace;
    private static int count = 0, max = Integer.getInteger("gdl.dumpmax", 20);
    static {
        try {
            String f = System.getProperty("gdl.dump");
            if (f != null) out = new PrintWriter(new FileWriter(f));
            String t = System.getProperty("gdl.trace");
            if (t != null) trace = new PrintWriter(new FileWriter(t));
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        Runtime.getRuntime().addShutdownHook(new Thread(() -> {
            if (out != null) out.close();
            if (trace != null) trace.close();
        }));
    }

    private static String nested(DummyTaxon d) {
        StringBuilder sb = new StringBuilder("{");
        boolean first = true;
        for (RealTaxon r : d.realTaxa) {
            if (!first) sb.append(',');
            sb.append(r.label);
            first = false;
        }
        for (DummyTaxon s : d.dummyTaxa) {
            if (!first) sb.append(',');
            sb.append(nested(s));
            first = false;
        }
        return sb.append('}').toString();
    }

    public static void subproblem(BookKeepingPerLevelDC book, int level) {
        if (out == null || count >= max) return;
        var tp = book.taxaPerLevel;
        double[][] rg = new double[tp.realTaxonCount][2];
        double[] dg = new double[tp.dummyTaxonCount];
        double score = book.calculateScoreAndGains(rg, dg);
        out.printf("P %d %d%n", count++, level);
        for (int i = 0; i < tp.realTaxonCount; ++i)
            out.printf("R %s %d%n", tp.realTaxa[i].label, tp.realTaxonPartition[i]);
        for (int i = 0; i < tp.dummyTaxonCount; ++i)
            out.printf("D %d %s%n", tp.dummyTaxonPartition[i], nested(tp.dummyTaxa[i]));
        out.printf("S %.17g%n", score);
        for (int i = 0; i < tp.realTaxonCount; ++i)
            out.printf("GR %s %.17g%n", tp.realTaxa[i].label, rg[i][tp.realTaxonPartition[i]]);
        for (int i = 0; i < tp.dummyTaxonCount; ++i)
            out.printf("GD %d %.17g%n", i, dg[i]);
        out.println("E");
        out.flush();
    }

    private static int level = 0, pass = 0;

    /** Called at the start of QFMDC.recurse: dumps the subproblem and marks it in the trace. */
    public static void enter(BookKeepingPerLevelDC book, int lvl) {
        level = lvl;
        if (trace != null) trace.printf("L %d %d %d%n", lvl, book.taxaPerLevel.realTaxonCount, book.taxaPerLevel.dummyTaxonCount);
        subproblem(book, lvl);
    }

    public static void passStart() {
        pass++;
        if (trace != null) trace.printf("F %d %d%n", level, pass);
    }

    public static void move(boolean dummy, int index, double gain) {
        if (trace == null) return;
        trace.printf("M %s %d %.17g%n", dummy ? "D" : "R", index, gain);
    }
}
