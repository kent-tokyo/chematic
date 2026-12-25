import uk.ac.cam.ch.wwmm.opsin.NameToStructure;
import uk.ac.cam.ch.wwmm.opsin.NameToStructureConfig;
import uk.ac.cam.ch.wwmm.opsin.OpsinResult;
import java.io.BufferedReader;
import java.io.BufferedOutputStream;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.List;
import java.util.stream.Collectors;

/**
 * Read one name per line and write "smiles TAB status TAB warnings TAB message"
 * in the same order, for scripts/validation/name_structure/compare.py.
 *
 * javac -cp opsin-cli.jar OpsinBatch.java
 * java -cp opsin-cli.jar:. OpsinBatch < names > out.tsv
 */
public class OpsinBatch {
    public static void main(String[] args) throws Exception {
        NameToStructure parser = NameToStructure.getInstance();
        List<String> names = new BufferedReader(
                new InputStreamReader(System.in, StandardCharsets.UTF_8))
                .lines().collect(Collectors.toList());
        List<String> rows = names.parallelStream().map(name -> {
            OpsinResult result = parser.parseChemicalName(name, new NameToStructureConfig());
            String warnings = result.getWarnings().stream()
                    .map(w -> w.getType().toString())
                    .distinct().collect(Collectors.joining(","));
            String smiles = result.getSmiles() == null ? "" : result.getSmiles();
            return smiles + "\t" + result.getStatus() + "\t" + warnings + "\t"
                    + result.getMessage().replaceAll("[\\t\\n\\r]", " ");
        }).collect(Collectors.toList());
        PrintStream out = new PrintStream(
                new BufferedOutputStream(System.out, 1 << 16), false, "UTF-8");
        rows.forEach(out::println);
        out.flush();
    }
}
