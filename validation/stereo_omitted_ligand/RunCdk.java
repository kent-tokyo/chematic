// Run cases.tsv and pairs.tsv through CDK and print `id<TAB>result`.
//
//   java -cp cdk-2.14.1.jar RunCdk.java validation/stereo_omitted_ligand
//
// CDK compares structures with its own stereo-aware identity search.

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.openscience.cdk.CDK;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.isomorphism.Pattern;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

public class RunCdk {
    interface Reader {
        String read(String text, String form1, String form2) throws Exception;
    }

    static final SmilesParser PARSER = new SmilesParser(SilentChemObjectBuilder.getInstance());

    static IAtomContainer parse(String smiles) throws Exception {
        return AtomContainerManipulator.suppressHydrogens(PARSER.parseSmiles(smiles));
    }

    static String mirror(String text) {
        return text.replace("@@", "\0").replace("@", "@@").replace("\0", "@");
    }

    static boolean same(String a, String b) throws Exception {
        return Pattern.findIdentical(parse(a)).matches(parse(b));
    }

    // A query without stereo matches both references.
    static String readSmiles(String text, String form1, String form2) throws Exception {
        boolean one = same(text, form1), two = same(text, form2);
        return one == two ? "unspecified" : one ? "form_1" : "form_2";
    }

    static boolean matches(String smarts, String smiles) throws Exception {
        return SmartsPattern.create(smarts).matches(parse(smiles));
    }

    static String readSmarts(String text, String form1, String form2) throws Exception {
        boolean one = matches(text, form1), two = matches(text, form2);
        return one && two ? "both" : one ? "form_1" : two ? "form_2" : "neither";
    }

    static String classify(Map<String, String> c, Reader reader) {
        String text = c.get("input"), form1 = c.get("form_1"), form2 = c.get("form_2");
        try {
            String result = reader.read(text, form1, form2);
            // With @ and @@ swapped, the input must give the other form.
            String swapped = reader.read(mirror(text), form2, form1);
            return result.equals(swapped) ? result : "inconsistent";
        } catch (Exception e) {
            return "error";
        }
    }

    static List<Map<String, String>> readTable(Path path) throws Exception {
        List<String> lines = Files.readAllLines(path);
        String[] names = lines.get(0).split("\t");
        List<Map<String, String>> rows = new ArrayList<>();
        for (String line : lines.subList(1, lines.size())) {
            String[] values = line.split("\t");
            Map<String, String> row = new HashMap<>();
            for (int i = 0; i < names.length; i++) row.put(names[i], values[i]);
            rows.add(row);
        }
        return rows;
    }

    public static void main(String[] args) throws Exception {
        System.err.println("# cdk " + CDK.getVersion());
        Path directory = Path.of(args[0]);
        for (Map<String, String> c : readTable(directory.resolve("cases.tsv"))) {
            Reader reader = c.get("kind").equals("smiles") ? RunCdk::readSmiles : RunCdk::readSmarts;
            System.out.println(c.get("id") + "\t" + classify(c, reader));
        }
        for (Map<String, String> p : readTable(directory.resolve("pairs.tsv"))) {
            String hit;
            try {
                hit = matches(p.get("smarts"), p.get("smiles")) ? "match" : "no match";
            } catch (Exception e) {
                hit = "error";
            }
            System.out.println(p.get("id") + "\t" + hit);
        }
    }
}
