#!/usr/bin/env python3

from setuptools import setup


""" Setup RBPBench """

setup(
    name='rbpbench',
    version='1.2.0',
    description='Evaluate CLIP-seq and other related genomic region data using a comprehensive collection of known RBP binding motifs with informative sequence- and annotation-based statistics',
    long_description=open('README.md').read(),
    url='https://github.com/michauhl/RBPBench',
    license='MIT',
    scripts=['bin/rbpbench', 
             'bin/batch_table_wrapper_rbpbench.py', 
             'bin/gtf_extract_gene_region_bed.py', 
             'bin/gtf_get_mpt_nt_freqs.py', 
             'bin/gtf_get_mpt_with_introns_nt_freqs.py', 
             'bin/gtf_get_gene_region_nt_freqs.py', 
             'bin/gtf_extract_exon_intron_region_bed.py', 
             'bin/bed_shift_regions.py', 
             'bin/gtf_extract_mpt_region_bed.py', 
             'bin/bed_print_first_n_pos.py', 
             'bin/bed_print_last_n_pos.py',
             'bin/gtf_extract_exon_intron_border_bed.py',
             'bin/create_custom_meme_motif_db.py',
             'bin/gtf_extract_tr_feat_bed.py',
             'bin/bed_merge_ol_reg.py',
             'bin/get_genomic_conservation_scores.py',
             'bin/batch_get_common_dataset_gene_ids.py',
             'bin/bed_extend_regions.py',
             'bin/gtf_extract_transcript_data.py',
             'bin/gtf_get_gene_transcripts.py',
             'bin/bed_tr_context_add_avg_con_scores.py',
             'bin/bed_gen_context_add_avg_con_scores.py',
             'bin/bed_tr_context_add_gene_infos.py',
             'bin/bed_guess_assembly.py',
             'bin/gtf_extract_all_annot_kmer_freqs.py',
             'bin/bed_sample_background_regions.py',
             'bin/biomart_get_gene2go_table.py',
             'bin/bed_liftover.py',
             ],
    packages=['rbpbench'],
    package_data={'rbpbench': ['content/*', 'content/motif_plots/*', 'content/gene_regions/*']},
    include_package_data=True,
    zip_safe=False,
)
