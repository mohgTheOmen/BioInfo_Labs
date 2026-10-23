
import java.io.*;
import java.nio.file.*;
import java.util.*;

public class GenomeAssembler {

    static final int MIN_OVERLAP = 10;

    static List<String> readFasta(Path path) throws IOException {
        List<String> reads = new ArrayList<>();
        StringBuilder current = new StringBuilder();

        for (String line : Files.readAllLines(path)) {
            line = line.trim().toUpperCase(Locale.ROOT);

            if (line.startsWith(">")) {
                if (current.length() > 0) { reads.add(current.toString()); current.setLength(0); }
            } else if (!line.isEmpty()) {
                current.append(line);
            }
        }

        if (current.length() > 0) reads.add(current.toString());
        return reads;
    }

    static int overlap(String a, String b, int min) {
        int max = Math.min(a.length(), b.length());
        for (int n = max; n >= min; n--) {
            if (a.regionMatches(a.length() - n, b, 0, n)) return n;
        }
        return 0;
    }

    static class Candidate {
        final int from, to, length;

        Candidate(int from, int to, int length) {
            this.from = from;
            this.to = to;
            this.length = length;
        }
    }

    static List<String> assemble(List<String> input) {
        List<String> unique = new ArrayList<>(new LinkedHashSet<>(input));
        unique.removeIf(s -> s.length() < MIN_OVERLAP || !s.matches("[ACGT]+"));
        unique.sort(Comparator.comparingInt(String::length).reversed());
        List<String> reads = new ArrayList<>();

        for (String s : unique) {
            boolean contained = false;

            for (String longer : reads) {
                if (longer.contains(s)) { contained = true; break; }
            }

            if (!contained) reads.add(s);
        }

        int n = reads.size();
        System.out.println("Unique noncontained reads: " + n);

        Map<String, List<Integer>> prefixIndex = new HashMap<>();
        for (int i = 0; i < n; i++) {
            String s = reads.get(i);
            prefixIndex.computeIfAbsent(
                s.substring(0, MIN_OVERLAP),
                k -> new ArrayList<>()
            ).add(i);
        }

        List<Candidate> edges = new ArrayList<>();

        for (int i = 0; i < n; i++) {
            String s = reads.get(i);
            Map<Integer, Integer> best = new HashMap<>();

            for (int k = MIN_OVERLAP; k <= s.length(); k++) {
                String suffix = s.substring(
                    s.length() - k,
                    s.length() - k + MIN_OVERLAP
                );
                List<Integer> matches = prefixIndex.get(suffix);

                if (matches == null) continue;

                for (int j : matches) {
                    if (i == j) continue;
                    String t = reads.get(j);

                    if (k >= t.length() || k >= s.length()) continue;
                    if (s.regionMatches(s.length() - k, t, 0, k)) {
                        best.merge(j, k, Math::max);
                    }
                }
            }

            for (var e : best.entrySet()) {
                edges.add(new Candidate(i, e.getKey(), e.getValue()));
            }
        }

        edges.sort(Comparator.comparingInt((Candidate c) -> c.length).reversed());
        int[] next = new int[n];
        int[] prev = new int[n];
        int[] ov = new int[n];
        Arrays.fill(next, -1);
        Arrays.fill(prev, -1);

        int joins = 0;
        for (Candidate c : edges) {
            if (next[c.from] != -1 || prev[c.to] != -1) continue;

            int node = c.to;
            boolean cycle = false;

            while (node != -1) {
                if (node == c.from) {
                    cycle = true;
                    break;
                }
                node = next[node];
            }

            if(cycle) continue;

            next[c.from] = c.to;
            prev[c.to] = c.from;
            ov[c.from] = c.length;
            joins++;
        }

        List<String> contigs=new ArrayList<>();
        for (int i = 0; i < n; i++) {
            if (prev[i] != -1) continue;

            StringBuilder sb = new StringBuilder(reads.get(i));
            int node = i;

            while (next[node] != -1) {
                int j = next[node];
                sb.append(reads.get(j).substring(ov[node]));
                node = j;
            }

            contigs.add(sb.toString());
        }

        contigs.sort(Comparator.comparingInt(String::length).reversed());
        System.out.println(
            "Overlap joins: " + joins + "; contigs: " + contigs.size()
        );
        return contigs;
    }

    static void writeFasta(Path output, List<String> contigs) throws IOException {
        try (BufferedWriter w = Files.newBufferedWriter(output)) {
            for (int i = 0; i < contigs.size(); i++) {
                String s = contigs.get(i);
                w.write(">contig_" + (i + 1) + " length=" + s.length());
                w.newLine();

                for (int p = 0; p < s.length(); p += 80) {
                    w.write(s, p, Math.min(80, s.length() - p));
                    w.newLine();
                }
            }
        }
    }

    static double calculateAccuracy(String assembled, String original) {
        int matchingBases = 0;
        int comparedBases = Math.min(assembled.length(), original.length());

        for (int i = 0; i < comparedBases; i++) {
            if (assembled.charAt(i) == original.charAt(i)) {
                matchingBases++;
            }
        }

        return original.isEmpty()
            ? 0.0
            : matchingBases * 100.0 / original.length();
    }

    public static void main(String[] args) throws IOException {
        String inputPath = "C:\\Users\\andre\\Desktop\\Facult8\\BioInfo\\BioInfo_Labs\\Lab4\\samples.fasta";
        String outputPath = "C:\\Users\\andre\\Desktop\\Facult8\\BioInfo\\BioInfo_Labs\\Lab4\\assembled.fasta";
        String checkPath = "C:\\Users\\andre\\Desktop\\Facult8\\BioInfo\\BioInfo_Labs\\Lab4\\GCF_002194405.1_ViralProj390412_genomic.fna";

        List<String> reads = readFasta(Path.of(inputPath));
        System.out.println("Input reads: " + reads.size());

        List<String> contigs = assemble(reads);
        writeFasta(Path.of(outputPath), contigs);

        for (int i = 0; i < Math.min(5, contigs.size()); i++) {
            System.out.println(
                "Contig " + (i + 1) + " length: " + contigs.get(i).length()
            );
        }

        String assembled = readFasta(Path.of(outputPath))
            .stream()
            .reduce("", String::concat);
        String original = readFasta(Path.of(checkPath))
            .stream()
            .reduce("", String::concat);

        double accuracy = calculateAccuracy(assembled, original);
        System.out.printf("Assembly accuracy: %.2f%%%n", accuracy);
    }
}
