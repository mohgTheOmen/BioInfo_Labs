import java.util.*;

public class GenomeSplitter {

    private static final int MIN_OVERLAP = 10;
    private static final Random random = new Random();

    public static List<String> splitGenome(
            String genome, int a, int b) {

        if (genome == null || genome.isEmpty()) {
            throw new IllegalArgumentException("Empty genome");
        }

        if (a <= MIN_OVERLAP || b < a) {
            throw new IllegalArgumentException(
                "Require 10 < a <= b"
            );
        }

        List<String> fragments = new ArrayList<>();
        int position = 0;

        while (position < genome.length()) {

            int length = a + random.nextInt(b - a + 1);
            int end = Math.min(position + length, genome.length());

            fragments.add(genome.substring(position, end));

            if (end == genome.length()) {
                break;
            }

            int maxAdvance = end - position - MIN_OVERLAP;
            int advance = 1 + random.nextInt(maxAdvance);

            position += advance;
        }

        Collections.shuffle(fragments);
        return fragments;
    }

    public static int overlap(String first, String second) {

        int max = Math.min(first.length(), second.length());

        for (int length = max; length >= MIN_OVERLAP; length--) {

            if (first.regionMatches(
                    first.length() - length,
                    second,
                    0,
                    length)) {
                return length;
            }
        }

        return 0;
    }

    public static String rebuildGenome(List<String> fragments) {

        if (fragments == null || fragments.isEmpty()) {
            return "";
        }

        List<String> sequences = new ArrayList<>(fragments);

        while (sequences.size() > 1) {

            int bestOverlap = 0;
            int bestI = -1;
            int bestJ = -1;

            for (int i = 0; i < sequences.size(); i++) {
                for (int j = 0; j < sequences.size(); j++) {

                    if (i == j) continue;

                    int currentOverlap = overlap(
                        sequences.get(i),
                        sequences.get(j)
                    );

                    if (currentOverlap > bestOverlap) {
                        bestOverlap = currentOverlap;
                        bestI = i;
                        bestJ = j;
                    }
                }
            }

            if (bestOverlap < MIN_OVERLAP) {
                throw new IllegalStateException(
                    "Cannot assemble all fragments: " +
                    "no overlap of at least 10 remains."
                );
            }

            String first = sequences.get(bestI);
            String second = sequences.get(bestJ);

            String merged = first +
                    second.substring(bestOverlap);

            sequences.remove(Math.max(bestI, bestJ));
            sequences.remove(Math.min(bestI, bestJ));

            sequences.add(merged);
        }

        return sequences.get(0);
    }

    public static void main(String[] args) {

        String genome =
            "ATGCGTACGTTAGCTAGGCTAACGTAGCTAGCTGATCGATCG";

        int a = 15;
        int b = 25;

        List<String> fragments = splitGenome(genome, a, b);

        System.out.println("Original genome:");
        System.out.println(genome);

        System.out.println("\nFragments:");
        for (String fragment : fragments) {
            System.out.println(fragment);
        }

        try {
            String rebuilt = rebuildGenome(fragments);

            System.out.println("\nRebuilt genome:");
            System.out.println(rebuilt);

            System.out.println("\nMatch: " +
                    genome.equals(rebuilt));

        } catch (IllegalStateException e) {
            System.out.println("Assembly failed: " +
                    e.getMessage());
        }
    }
}
