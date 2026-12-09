#!/usr/bin/env python3

import subprocess
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "gff" / "convert_tRNAScanSE_to_gff3.pl"
INPUT = (
    "Sequence\t\nName\t\n--------\t\n"
    "ctg1\t1\t100\t200\tLeu\tCAA\t138\t160\t75.6\n"
    "ctg1\t2\t400\t300\tLeu\tCAG\t360\t338\t70.0\tpseudo\n"
    "ctg2\t3\t500\t570\tSup\tTTA\t0\t0\t65.0\n"
    "ctg2\t4\t770\t700\tGly\tCCC\t0\t0\t66.0\n"
)


class ConvertTRNAScanTest(unittest.TestCase):
    def convert(self, *options):
        with tempfile.TemporaryDirectory() as directory:
            input_path = Path(directory) / "input.out"
            input_path.write_text(INPUT)
            result = subprocess.run(
                ["perl", str(SCRIPT), "--input", str(input_path), *options],
                capture_output=True, text=True, check=True,
            )
        self.assertEqual(result.stderr, "")
        lines = result.stdout.splitlines()
        self.assertEqual(lines.pop(0), "##gff-version 3")
        features = []
        for line in lines:
            columns = line.split("\t")
            self.assertEqual(len(columns), 9)
            attributes = dict(field.split("=", 1) for field in columns[8].split(";"))
            features.append((columns, attributes))
        return features

    def check_hierarchy(self, features, expected_exons):
        ids = [attributes["ID"] for _, attributes in features]
        self.assertEqual(len(ids), len(set(ids)))
        for index, (exon_ranges, strand) in enumerate(expected_exons, 1):
            gene, trna, *exons = [
                (columns, attributes) for columns, attributes in features
                if attributes["ID"].startswith(f"tRNA-{['Leu', 'Leu', 'Xxx', 'Gly'][index - 1]}{index}_")
            ]
            self.assertEqual(gene[0][2], "gene")
            self.assertEqual(trna[0][2], "tRNA")
            self.assertEqual(trna[1]["Parent"], gene[1]["ID"])
            self.assertEqual(trna[0][3:5], gene[0][3:5])
            self.assertEqual([(int(exon[0][3]), int(exon[0][4])) for exon in exons], exon_ranges)
            for columns, attributes in [gene, trna, *exons]:
                self.assertEqual(columns[6], strand)
                if columns[2] == "exon":
                    self.assertEqual(attributes["Parent"], trna[1]["ID"])
            self.assertTrue(all(exon[0][2] == "exon" for exon in exons))
        reverse_gene = next(attributes for columns, attributes in features
                            if attributes["ID"] == "tRNA-Leu2_gene")
        self.assertEqual(reverse_gene["pseudogene"], "unknown")
        self.assertEqual(features[1][1]["product"], "tRNA-Leu")
        self.assertEqual(features[1][1]["anticodon"], "CAA")

    def test_introns(self):
        self.check_hierarchy(self.convert(), [
            ([(100, 137), (161, 200)], "+"),
            ([(300, 337), (361, 400)], "-"),
            ([(500, 570)], "+"),
            ([(700, 770)], "-"),
        ])

    def test_ignore_introns(self):
        self.check_hierarchy(self.convert("--ignoreIntrons"), [
            ([(100, 200)], "+"),
            ([(300, 400)], "-"),
            ([(500, 570)], "+"),
            ([(700, 770)], "-"),
        ])


if __name__ == "__main__":
    unittest.main()
