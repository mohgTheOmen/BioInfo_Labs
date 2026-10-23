import java.io.*;
import java.util.*;

public class GenomeSampler {

    public static String readFasta(String path) throws IOException {
        StringBuilder genome = new StringBuilder();

        try (BufferedReader reader =
                     new BufferedReader(new FileReader(path))) {

            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith(">")) {
                    continue;
                }

                genome.append(line.trim().toUpperCase());
            }
        }

        return genome.toString();
    }

    public static List<String> sampleGenome(
            String genome,
            int sampleCount,
            int minLength,
            int maxLength) {

        if (genome == null || minLength <= 0 ||
                maxLength < minLength ||
                genome.length() < maxLength ||
                sampleCount <= 0) {
            throw new IllegalArgumentException(
                "Invalid sampling parameters"
            );
        }

        List<String> samples = new ArrayList<>();
        Random random = new Random();

        int maxStart = genome.length() - maxLength;

        for (int i = 0; i < sampleCount; i++) {

            int regionStart = (int)
                ((long) i * (maxStart + 1) / sampleCount);

            int regionEnd = (int)
                ((long) (i + 1) * (maxStart + 1)
                    / sampleCount) - 1;

            int start;
            if (regionEnd < regionStart) {
                start = Math.min(regionStart, maxStart);
            } else {
                start = regionStart +
                    random.nextInt(regionEnd - regionStart + 1);
            }

            int length = minLength +
                    random.nextInt(maxLength - minLength + 1);

            samples.add(
                genome.substring(start, start + length)
            );
        }
        Collections.shuffle(samples, random);

        return samples;
    }

    public static void writeFasta(
            List<String> samples,
            String outputPath) throws IOException {

        try (BufferedWriter writer =
                     new BufferedWriter(new FileWriter(outputPath))) {

            for (int i = 0; i < samples.size(); i++) {

                writer.write(">sample_" + (i + 1));
                writer.newLine();

                writer.write(samples.get(i));
                writer.newLine();
            }
        }
    }

    public static void main(String[] args) {

        String inputPath = "C:\\Users\\andre\\Desktop\\Facult8\\BioInfo\\BioInfo_Labs\\Lab4\\GCF_002194405.1_ViralProj390412_genomic.fna";
        String outputPath = "C:\\Users\\andre\\Desktop\\Facult8\\BioInfo\\BioInfo_Labs\\Lab4\\samples.fasta";

        int sampleCount = 20000;
        int minLength = 100;
        int maxLength = 150;

        try {
            String genome = readFasta(inputPath);

            List<String> samples = sampleGenome(
                genome,
                sampleCount,
                minLength,
                maxLength
            );

            writeFasta(samples, outputPath);

        } catch (IOException | IllegalArgumentException e) {
            System.out.println("Error: " + e.getMessage());
        }
    }    
}
