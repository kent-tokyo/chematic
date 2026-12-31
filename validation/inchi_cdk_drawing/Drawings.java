import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.Base64;
import org.openscience.cdk.CDK;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.inchi.InChIGeneratorFactory;
import org.openscience.cdk.io.MDLV2000Reader;
import org.openscience.cdk.silent.AtomContainer;
import io.github.dan2097.jnainchi.InchiFlag;
import io.github.dan2097.jnainchi.JnaInchi;

// Isolated diagnostic only. The deprecated setting is shared by the JVM.
@SuppressWarnings("deprecation")
class Drawings {
    static InChIGeneratorFactory factory;

    static String clean(String message) {
        return String.valueOf(message).replaceAll("[\\t\\r\\n]", " ");
    }

    static void run(String id, String text) throws Exception {
        var direct = JnaInchi.molToInchi(text);
        String ref = direct.getInchi();
        if (ref == null || !ref.startsWith("InChI=1S/"))
            throw new IOException("Direct generation failed for " + id);
        System.out.println("CASE\t" + id + "\tdirect\t" + ref + "\t" +
                           JnaInchi.inchiToInchiKey(ref).getInchiKey());
        for (boolean ignore : new boolean[]{true, false}) {
            factory.setIgnoreAromaticBonds(ignore);
            for (boolean explicit : new boolean[]{false, true}) {
                String label = id + "\t" + (explicit ? "flags" : "one") + "_" + ignore + "\t";
                try (var reader = new MDLV2000Reader(new StringReader(text))) {
                    var mol = reader.read(new AtomContainer());
                    try {
                        // Java resolves the first form below to the instance overload.
                        // The second form is static in 2.14.1 and an instance call in 2.8.
                        var gen = explicit ? factory.getInChIGenerator(mol, new InchiFlag[0])
                                           : factory.getInChIGenerator(mol);
                        String inchi = gen.getInchi();
                        if (inchi == null || !inchi.startsWith("InChI=1S/"))
                            throw new CDKException(clean(gen.getMessage()));
                        System.out.println("CASE\t" + label + inchi + "\t" + gen.getInchiKey());
                    } catch (CDKException | RuntimeException failure) {
                        System.out.println("CASE\t" + label + "ERROR\tgeneration: " + clean(failure.getMessage()));
                    }
                } catch (CDKException | RuntimeException failure) {
                    System.out.println("CASE\t" + label + "ERROR\tparse: " + clean(failure.getMessage()));
                }
            }
        }
    }

    public static void main(String[] args) throws Exception {
        factory = InChIGeneratorFactory.getInstance();
        boolean initial = factory.getIgnoreAromaticBonds();
        System.err.printf("CDK %s, InChI %s, default ignoreAromaticBonds=%s%n",
                         CDK.getVersion(), JnaInchi.getInchiLibraryVersion(), initial);
        try {
            if (args.length == 0) {
                var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
                for (String line; (line = input.readLine()) != null; ) {
                    String[] parts = line.split("\t", 2);
                    run(parts[0], new String(Base64.getDecoder().decode(parts[1]), StandardCharsets.UTF_8));
                }
            } else {
                for (String file : args) run(file, Files.readString(Path.of(file)));
            }
        } finally {
            factory.setIgnoreAromaticBonds(initial);
        }
    }
}
