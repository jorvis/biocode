#!/usr/bin/env python3

import os
import subprocess
import sys
import tempfile
import unittest


ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
CONVERTER = os.path.join(ROOT, 'gff', 'convert_gff3_to_ncbi_tbl.py')


class Gff3ToTblTest(unittest.TestCase):
    def convert(self, rna_attributes, polypeptide=''):
        gff = (
            '##gff-version 3\n'
            'JA01000001\tAUG\tgene\t91\t2658\t.\t-\t.\tID=g1;locus_tag=K_g1\n'
            'JA01000001\tAUG\tmRNA\t91\t2658\t.\t-\t.\tID=g1.t1;Parent=g1;'
            'locus_tag=K_g1;{}\n'
            'JA01000001\tAUG\tCDS\t94\t2658\t.\t-\t0\tID=g1.t1.cds;Parent=g1.t1\n'
            'JA01000001\tAUG\texon\t94\t2658\t.\t-\t.\tID=g1.t1.exon1;Parent=g1.t1\n'
            '{}'
        ).format(rna_attributes, polypeptide)
        with tempfile.TemporaryDirectory() as directory:
            input_path = os.path.join(directory, 'input.gff3')
            output_base = os.path.join(directory, 'output')
            with open(input_path, 'w') as input_file:
                input_file.write(gff)
            env = os.environ.copy()
            env['PYTHONPATH'] = os.path.join(ROOT, 'lib') + os.pathsep + env.get('PYTHONPATH', '')
            subprocess.run(
                [sys.executable, CONVERTER, '-i', input_path, '-o', output_base,
                 '-ln', 'LAB', '-nap', 'JA'],
                env=env, check=True, capture_output=True, text=True,
            )
            with open(output_base + '.tbl') as output_file:
                return output_file.read()

    def test_mrna_product_is_exported(self):
        output = self.convert('protein_id=K_g1;product=Transcription factor')
        self.assertIn('2658\t91\tgene\n\t\t\tlocus_tag\tK_g1\n', output)
        for feature in ('mRNA', 'CDS'):
            self.assertIn(
                '2658\t94\t{}\n\t\t\tprotein_id\tgnl|LAB|K_g1\n'
                '\t\t\ttranscript_id\tgnl|LAB|mrna.K_g1\n'
                '\t\t\tproduct\tTranscription factor\n'.format(feature),
                output,
            )

    def test_product_name_is_exported(self):
        output = self.convert('product_name=RNA product')
        self.assertEqual(output.count('\t\t\tproduct\tRNA product\n'), 2)

    def test_polypeptide_annotation_takes_precedence(self):
        polypeptide = (
            'JA01000001\tAUG\tpolypeptide\t94\t2658\t.\t-\t.\t'
            'ID=p1;Parent=g1.t1;product=Protein product\n'
        )
        output = self.convert('product=RNA product', polypeptide)
        self.assertEqual(output.count('\t\t\tproduct\tProtein product\n'), 2)
        self.assertNotIn('RNA product', output)

    def test_unannotated_mrna_remains_unannotated(self):
        output = self.convert('protein_id=K_g1')
        self.assertNotIn('\t\t\tproduct\t', output)
        self.assertNotIn('\t\t\tprotein_id\t', output)


if __name__ == '__main__':
    unittest.main()
