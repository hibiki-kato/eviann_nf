nextflow.enable.dsl = 2

// C2: Combine (gene/protein merge) — combine_gene_protein_gff.pl is called
// THREE times in eviann.sh with different flags (1st pass L579, 2nd pass
// L726, final pass L866/945). This script is 1578 lines and was NOT read
// in full — these processes replicate the exact CLI calls from eviann.sh's
// call sites, but its internal file-naming contract (it writes
// $prefix.{k,u,unused_proteins}.gff.tmp into cwd) is taken on faith from
// those call sites, not verified against the script body. Treat this
// module as the part of the wrapper most likely to need correction once
// run against real data.
//
// `--annotated` inputs that eviann.sh built inline via `<(gffread -F ...)`
// are now separate upstream GFFREAD_FORMAT calls in main.nf, passed in as
// plain path inputs — keeps gffread itself out of this file.

process COMBINE_FIRST_PASS {
  // eviann.sh L579-586: initial merge of transcripts + protein alignment.
  // Produces the k.gff used as the positive-training-set source for B2.
  // `annotated` = filter_by_class_code.pl(protref_annotated) | gffread -F
  //
  // Verified against combine_gene_protein_gff.pl itself (1578 lines, read
  // in full): --mito is read unconditionally tolerant of a missing file
  // (`if(defined($mito_file))`, no die on open() failure) but eviann.sh
  // passes it on every pass, so we do too. --names/--proteins are skipped
  // here exactly as in the original 1st-pass call (both optional, gated
  // by `if(defined(...))`/`unless($proteins eq "")`).
  label 'bigmem'
  input:
    path palign_fixed
    path annotated
    path genome
    val  genome_prefix
    path mito_ctg_list
  output:
    path "${genome_prefix}.k.gff",   emit: k_gff
    path "${genome_prefix}.u.gff",   emit: u_gff
    path "${genome_prefix}.unused_proteins.gff", emit: unused_proteins_gff

  script:
  """
  cat ${palign_fixed} | perl ${params.eviann_src}/combine_gene_protein_gff.pl \
    --prefix ${genome_prefix} \
    --annotated ${annotated} \
    --genome ${genome} \
    --mito ${mito_ctg_list} \
    --pwms <(echo "") \
    --transdecoder <(echo "") \
    1>combine.out 2>&1

  mv ${genome_prefix}.k.gff.tmp ${genome_prefix}.k.gff
  mv ${genome_prefix}.u.gff.tmp ${genome_prefix}.u.gff
  mv ${genome_prefix}.unused_proteins.gff.tmp ${genome_prefix}.unused_proteins.gff
  """
}

process COMBINE_SECOND_PASS {
  // eviann.sh L726-736: re-run with --pwms once B2's PWMs exist.
  // `annotated` = GFFREAD_FORMAT(protref_splicefiltered_annotated)
  // Confirmed --pwms format: compute_junction_scores_bed.pl prints a
  // "zoeHMM" header (its L105) that combine_gene_protein_gff.pl's parser
  // matches exactly (its L369) — coding.pwm IS consumed for real here,
  // not a no-op. It only reads the order-0 Donor/Acceptor sections
  // ("Donor 0HMM"/"Acceptor 0HMM"), ignoring the order-1/2 sections the
  // PWM file also contains.
  label 'bigmem'
  input:
    path palign_fixed
    path annotated
    path genome
    path coding_pwm
    val  genome_prefix
    path mito_ctg_list
  output:
    path "${genome_prefix}.k.gff.2nd", emit: k_gff
    path "${genome_prefix}.u.gff.2nd", emit: u_gff
    path "${genome_prefix}.unused_proteins.gff.2nd", emit: unused_proteins_gff

  script:
  """
  cat ${palign_fixed} | perl ${params.eviann_src}/combine_gene_protein_gff.pl \
    --prefix ${genome_prefix} \
    --annotated ${annotated} \
    --genome ${genome} \
    --mito ${mito_ctg_list} \
    --transdecoder <(echo "") \
    --pwms ${coding_pwm} \
    1>combine.out 2>&1

  mv ${genome_prefix}.k.gff.tmp ${genome_prefix}.k.gff.2nd
  mv ${genome_prefix}.u.gff.tmp ${genome_prefix}.u.gff.2nd
  mv ${genome_prefix}.unused_proteins.gff.tmp ${genome_prefix}.unused_proteins.gff.2nd
  """
}

process REFORMAT_K_GFF_FOR_CLUSTERING {
  // eviann.sh L739: rewrite k.gff records so gffread --cluster-only can
  // group exons under their transcript id (pure perl, no external tool).
  label 'local_only'
  input:
    path k_gff_2nd_pass
  output:
    path "k_for_cluster.gff", emit: reformatted
  script:
  """
  perl -F'\\t' -ane '{unless(\$F[2] eq "gene" || \$F[0]=~/^#/){if(\$F[8] =~ /^ID=(\\S+);Parent=(\\S+);EvidenceProteinID=(\\S+);EvidenceTranscriptID=(\\S+);StartCodon/){\$F[8]="ID=\$4";\$tid=\$4;}else{\$F[8]="Parent=\$tid"}print join("\\t",@F),"\\n"}}' ${k_gff_2nd_pass} > k_for_cluster.gff
  """
}

process DETECT_READTHROUGHS {
  // eviann.sh L741: detect_readthroughs.pl (eviann's own script) on the
  // gffread --cluster-only output (clustering itself is the shared
  // GFFREAD_CLUSTER process, called from main.nf).
  label 'local_only'
  input:
    path clustered_gff
  output:
    path "readthroughs.txt", emit: readthroughs
  script:
  """
  perl ${params.eviann_src}/detect_readthroughs.pl < ${clustered_gff} > readthroughs.txt
  """
}

process BUILD_NAMES_TABLE {
  // eviann.sh L872: maps each transcript_id -> its original oId (the name
  // before MSTRG/STRG renumbering during gffcompare merges). On the final
  // pass, combine_gene_protein_gff.pl uses this to recognize transcripts
  // tagged "_EXTERNAL" and exempt them from the TPM/sample-count filter
  // it otherwise applies to assembled (MSTRG/STRG-named) transcripts
  // (its L1180) — skipping this flag would make that exemption silently
  // not happen.
  label 'local_only'
  input:
    path all_combined_gtf
  output:
    path "names_table.txt", emit: names_table
  script:
  """
  perl -F'\\t' -ane '{if(\$F[2] eq "transcript"){print "\$1 \$3\\n" if(\$F[8] =~ /transcript_id "(\\S+)"; gene_id "(\\S+)"; oId "(\\S+)";/);}}' ${all_combined_gtf} > names_table.txt
  """
}

process COMBINE_FINAL_PASS {
  // eviann.sh L865-878 (--final_pass): consumes C3's fixed_cds.txt and the
  // full palign.all.gff + protref.all.annotated.class.gff evidence stack,
  // plus the PWMs directly, to make the final CDS/lncRNA calls. Also
  // passes --names (see BUILD_NAMES_TABLE) and --proteins (used only for
  // functional-annotation notes in the script, combine_gene_protein_gff.pl
  // L337-351 — not load-bearing for gene-model structure, but wired for
  // fidelity).
  label 'bigmem'
  input:
    path palign_all
    path protref_all_annotated_class
    path genome
    path fixed_cds_txt
    path coding_pwm
    val  genome_prefix
    val  lncrna_tpm
    val  output_partial
    path mito_ctg_list
    path names_table
    path proteins_fasta
  output:
    path "${genome_prefix}.k.gff", emit: k_gff
    path "${genome_prefix}.u.gff", emit: u_gff

  script:
  """
  cat ${palign_all} | perl ${params.eviann_src}/combine_gene_protein_gff.pl \
    --prefix ${genome_prefix} \
    --annotated ${protref_all_annotated_class} \
    --genome ${genome} \
    --transdecoder ${fixed_cds_txt} \
    --pwms ${coding_pwm} \
    --names ${names_table} \
    --mito ${mito_ctg_list} \
    --final_pass \
    --proteins ${proteins_fasta} \
    --output_partial ${output_partial} \
    --lncrnamintpm ${lncrna_tpm} \
    1>combine.out 2>&1

  mv ${genome_prefix}.k.gff.tmp ${genome_prefix}.k.gff
  mv ${genome_prefix}.u.gff.tmp ${genome_prefix}.u.gff
  """
}
