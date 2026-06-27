nextflow.enable.dsl = 2

// Final EviAnn stages after the evidence/protein final combine. These are kept
// separate from combine.nf because they transform final gene-model products:
// locus reassignment, pseudogene labeling, and sequence export.

process REASSIGN_LOCI {
  // eviann.sh L968-980: derive final locus ids from coding-sequence clusters.
  publishDir "${params.outdir}/final", mode: 'copy'
  label 'bigmem'
  input:
    path k_gff
    path u_gff
    val  genome_prefix
  output:
    path "${genome_prefix}.gff", emit: gff
    path "${genome_prefix}.k.std.gff", emit: k_std_gff
    path "${genome_prefix}.locus_transcripts", emit: locus_transcripts

  script:
  """
  ${params.tools.gffread} -F ${k_gff} \
    | tee ${genome_prefix}.k.std.gff.tmp \
    | ${params.tools.gffread} --tlf \
    | perl -F'\\t' -ane '{if(\$F[8]=~/CDS=([0-9]+):([0-9]+);/) {\$offset=(\$2-\$1)<=16 ? 0 : 8; \$F[3]=\$1+\$offset;\$F[4]=\$2-\$offset;\$F[8]=(split(/;/,\$F[8]))[0];print join("\t",@F),"\n";}}' \
    | ${params.tools.gffread} --cluster-only \
    | awk -F'\\t' '{if(\$3=="locus"){split(\$9,a,";");print substr(a[1],5)" "substr(a[2],13)}}' > ${genome_prefix}.locus_transcripts.tmp

  mv ${genome_prefix}.locus_transcripts.tmp ${genome_prefix}.locus_transcripts
  mv ${genome_prefix}.k.std.gff.tmp ${genome_prefix}.k.std.gff

  ${params.tools.gffread} -F --keep-exon-attrs --keep-genes --sort-alpha \
    <(sed 's/Class=.;//' ${genome_prefix}.k.std.gff | perl ${params.eviann_src}/reassign_transcripts.pl ${genome_prefix}.locus_transcripts) \
    ${u_gff} \
    | awk -F '\t' '{if(\$0 ~ /^# gffread/){print "# EviAnn automated annotation"}else{if(\$3!=prev){counter=1}if(\$9 ~ /^Parent=/){print \$0";ID="substr(\$9,8)":"\$3":"counter;counter++;}else{print \$0}prev=\$3;}}' > ${genome_prefix}.gff.tmp
  mv ${genome_prefix}.gff.tmp ${genome_prefix}.gff
  """
}

process LABEL_PSEUDOGENES_AND_EXPORT_FASTA {
  // eviann.sh L983 onward: label processed pseudogenes when possible and always
  // export final transcript/protein FASTA files from the final annotation.
  publishDir "${params.outdir}/final", mode: 'copy'
  label 'bigmem'
  input:
    path gff
    path genome
    val  genome_prefix
  output:
    path "${genome_prefix}.pseudo_label.gff", emit: pseudo_label_gff
    path "${genome_prefix}.proteins.fasta", emit: proteins_fasta
    path "${genome_prefix}.transcripts.fasta", emit: transcripts_fasta

  script:
  """
  ${params.tools.gffread} -S -g ${genome} -y ${genome_prefix}.proteins.fasta ${gff}

  perl ${params.eviann_src}/ufasta.pl extract -f <(awk -F'\\t' '{if(\$3=="exon"){split(\$9,a,";");print substr(a[1],8);}}' ${gff} | uniq -d) < ${genome_prefix}.proteins.fasta > proteins.mex.fasta.tmp
  mv proteins.mex.fasta.tmp proteins.mex.fasta

  perl ${params.eviann_src}/ufasta.pl extract -f <(awk -F'\\t' '{if(\$3=="exon"){split(\$9,a,";");print substr(a[1],8);}}' ${gff} | uniq -c | perl -ane '{(\$gene,\$junk)=split(/-/,\$F[1]);\$max_count{\$gene}=\$F[0] if(\$max_count{\$gene}<\$F[0]);\$transcripts{\$gene}.="\$F[1]\n";}END{foreach \$k(keys %max_count){if(\$max_count{\$k}==1){print \$transcripts{\$k}}}}') < ${genome_prefix}.proteins.fasta > proteins.sex.fasta.tmp
  mv proteins.sex.fasta.tmp proteins.sex.fasta

  if [ -s proteins.mex.fasta ] && [ -s proteins.sex.fasta ]; then
    ${params.tools.makeblastdb} -dbtype prot -input_type fasta -in proteins.mex.fasta -out proteins.mex 1>makeblastdb.sex2mex.out 2>&1
    ${params.tools.blastp} -db proteins.mex -query proteins.sex.fasta -out sex2mex.blastp.tmp -evalue 0.000001 -outfmt "6 qseqid qlen length pident bitscore sseqid" -num_alignments 5 -seg yes -soft_masking true -lcase_masking -max_hsps 1 -num_threads ${task.cpus} 1>blastp5.out 2>&1
    mv sex2mex.blastp.tmp sex2mex.blastp
    perl -ane '{
      @f1=split(/-/,\$F[0]);
      @f2=split(/-/,\$F[5]);
      if(\$F[3]>95 && \$F[2]/(\$F[1]+1)>0.95 && not(\$f1[0] eq \$f2[0])){\$pseudo{\$f1[0]}=1;}
    }END{
      open(FILE,"${gff}");
      while(\$line=<FILE>){
        chomp(\$line);
        @f=split(/\t/,\$line);
        (\$id,\$junk)=split(/;/,\$f[8]);
        (\$loc_id,\$junk)=split(/-/,\$id);
        if(\$f[2] eq "mRNA" || \$f[2] eq "gene"){
          if(defined(\$pseudo{substr(\$loc_id,3)})){
            \$line=~s/gene_biotype=protein_coding/gene_biotype=processed_pseudogene/;
            print "\$line;pseudo=true\n";
            \$printcds=0;
          }else{
            print "\$line\n";
            \$printcds=1;
          }
        }elsif(\$f[2] eq "CDS"){
          print "\$line\n" if(\$printcds);
        }else{
          print "\$line\n";
        }
      }
    }' sex2mex.blastp > ${genome_prefix}.pseudo_label.gff.tmp
    mv ${genome_prefix}.pseudo_label.gff.tmp ${genome_prefix}.pseudo_label.gff
  else
    cp ${gff} ${genome_prefix}.pseudo_label.gff
  fi

  ${params.tools.gffread} -S -g ${genome} -y ${genome_prefix}.proteins.fasta -w ${genome_prefix}.transcripts.fasta ${genome_prefix}.pseudo_label.gff
  """
}
