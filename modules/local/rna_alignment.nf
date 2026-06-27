nextflow.enable.dsl = 2

// RNA evidence alignment and transcript assembly. The command choices here are
// intentionally close to eviann.sh so this workflow remains an auditable port,
// not a Nextflow-specific reimplementation.

process HISAT2_MAP_PAIRED {
  label 'bigmem'
  conda "${projectDir}/modules/nf-core/hisat2/align/environment.yml"
  container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
      'oras://community.wave.seqera.io/library/hisat2_samtools:5a258fe6e30b2c20' :
      'community.wave.seqera.io/library/hisat2_samtools:6ca0ef72b662d5c8' }"
  input:
    path index
    tuple val(sample), path(reads)
    path max_intron_file
  output:
    tuple val(sample), path("${sample}.sorted.bam"), emit: bam
  script:
  """
  MAX_INTRON=\$(cat ${max_intron_file})
  INDEX=\$(find -L ./ -name "*.1.ht2*" | sed 's/\\.1.ht2.*\$//')
  ${params.tools.hisat2} -x \$INDEX -p ${task.cpus} --min-intronlen 20 --max-intronlen "\$MAX_INTRON" \
      -1 ${reads[0]} -2 ${reads[1]} \
    | ${params.tools.samtools} view -bhS /dev/stdin \
    | ${params.tools.samtools} sort -@ ${task.cpus} -m 1G -T sts -O bam -o ${sample}.sorted.bam
  """
}

process HISAT2_MAP_SINGLE {
  label 'bigmem'
  conda "${projectDir}/modules/nf-core/hisat2/align/environment.yml"
  container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
      'oras://community.wave.seqera.io/library/hisat2_samtools:5a258fe6e30b2c20' :
      'community.wave.seqera.io/library/hisat2_samtools:6ca0ef72b662d5c8' }"
  input:
    path index
    tuple val(sample), path(reads)
    path max_intron_file
  output:
    tuple val(sample), path("${sample}.sorted.bam"), emit: bam
  script:
  """
  MAX_INTRON=\$(cat ${max_intron_file})
  INDEX=\$(find -L ./ -name "*.1.ht2*" | sed 's/\\.1.ht2.*\$//')
  ${params.tools.hisat2} -x \$INDEX -p ${task.cpus} --min-intronlen 20 --max-intronlen "\$MAX_INTRON" \
      -U ${reads} \
    | ${params.tools.samtools} view -bhS /dev/stdin \
    | ${params.tools.samtools} sort -@ ${task.cpus} -m 1G -T sts -O bam -o ${sample}.sorted.bam
  """
}

process MINIMAP2_MAP {
  // Long reads: Iso-Seq / ONT / assembled transcripts from related species.
  label 'bigmem'
  input:
    path genome
    tuple val(sample), path(reads)
    path max_intron_file
    val  splice_preset   // 'splice' or 'splice:hq'
  output:
    tuple val(sample), path("${sample}.sorted.bam"), emit: bam
  script:
  """
  MAX_INTRON=\$(cat ${max_intron_file})
  ${params.tools.minimap2} -a -u f -x ${splice_preset} -t ${task.cpus} -G "\$MAX_INTRON" ${genome} ${reads} \
    | ${params.tools.samtools} view -bhS /dev/stdin \
    | ${params.tools.samtools} sort -@ ${task.cpus} -m 1G -T sts -O bam -o ${sample}.sorted.bam
  """
}

process STRINGTIE_ASSEMBLE_RNA {
  // eviann.sh run_stringtie.sh: plain stringtie followed by TPM/FPKM filtering.
  label 'bigmem'
  input:
    tuple val(sample), path(bam)
    val  min_tpm
  output:
    path "${sample}.tissue.gtf", emit: tissue_gtf
  script:
  """
  ${params.tools.stringtie} -p ${task.cpus} ${bam} \
    | awk -F '\t' 'BEGIN{flag=0}{if(\$3=="transcript"){n=split(\$9,a,";");for(i=1;i<=n;i++){if(a[i] ~ /TPM/){m=split(a[i],b,"\\\"");tpm=b[m-1];}else if(a[i] ~ /FPKM/){m=split(a[i],b,"\\\"");fpkm=b[m-1];}}if(fpkm > '${min_tpm}' || tpm > '${min_tpm}') flag=1; else flag=0;}if(flag){print \$0}}' \
    > ${sample}.tissue.gtf.tmp
  mv ${sample}.tissue.gtf.tmp ${sample}.tissue.gtf
  """
}

process STRINGTIE_ASSEMBLE_ISO {
  // eviann.sh run_stringtie_lr.sh: StringTie long-read mode, no TPM filter.
  label 'bigmem'
  input:
    tuple val(sample), path(bam)
  output:
    path "${sample}.tissue.gtf", emit: tissue_gtf
  script:
  """
  ${params.tools.stringtie} -p ${task.cpus} ${bam} -L -o ${sample}.tissue.gtf.tmp
  mv ${sample}.tissue.gtf.tmp ${sample}.tissue.gtf
  """
}

process MERGE_TISSUE_GTFS {
  // eviann.sh: single-tissue runs get synthetic sample/TPM suffixes; multi-
  // tissue runs are filtered by sample support or high TPM after gffcompare.
  label 'bigmem'
  input:
    path tissue_gtfs
    val  genome_prefix
  output:
    path "merged.gtf", emit: merged_gtf
  script:
  """
  printf '%s
' ${tissue_gtfs} | sort -V > tissue_gtfs.list
  set -- \$(cat tissue_gtfs.list)
  OUTCOUNT=\$#

  if [ "\$OUTCOUNT" -eq 1 ]; then
    grep -v '^#' "\$1" \
      | perl -F'\\t' -ane '{
          if(\$F[2] eq "transcript"){
            if(\$F[8]=~/transcript_id "(\\S+)";/){
              \$transcript=\$1;
              \$tpm=1;
              \$tpm=\$1 if(\$F[8] =~ /TPM "(\\S+)";/);
              \$new_transcript_id="M\$transcript:1:\$tpm";
            }
          }
          \$F[8]=~s/transcript_id "\$transcript";/transcript_id "\$new_transcript_id";/;
          print join("\\t",@F);
        }' > merged.gtf.tmp
  else
    ${params.tools.gffcompare} -ST ${tissue_gtfs} -o ${genome_prefix}.tmp -p MSTRG
    awk '{tpm=0;num_samples=0;split(\$1,t,"|");tname=t[1];for(i=4;i<=NF;i++){if(\$i ~ /^q/){num_samples++;split(\$i,a,"|");if(a[5]>tpm){tpm=a[5]}}}print tname" "tpm" "num_samples}' ${genome_prefix}.tmp.tracking > max_tpm.samples.txt
    NUM_TISSUES="\$OUTCOUNT" perl -F'\\t' -ane '
      BEGIN{
        \$thresh=int(\$ENV{"NUM_TISSUES"})/10;
        open(FILE,"max_tpm.samples.txt");
        while(\$line=<FILE>){
          chomp(\$line);
          @f=split(/\s+/,\$line);
          \$tpm{\$f[0]}=\$f[1];
          \$samples{\$f[0]}=\$f[2];
        }
      }{
        if(\$F[2] eq "transcript"){
          \$flag=0;
          if(\$F[8]=~/transcript_id "(\\S+)";/){
            \$transcript=\$1;
            \$new_transcript_id="\$transcript:\$samples{\$transcript}:\$tpm{\$transcript}";
            \$flag=1 if(\$samples{\$transcript}>=\$thresh || \$tpm{\$transcript}>=100);
          }else{
            die("no transcript id found on line ".join("\\t",@F));
          }
        }
        \$F[8]=~s/transcript_id "\$transcript";/transcript_id "\$new_transcript_id";/;
        print join("\\t",@F) if(\$flag);
      }' ${genome_prefix}.tmp.combined.gtf > merged.gtf.tmp
  fi

  mv merged.gtf.tmp merged.gtf
  """
}

process JUNCTION_COUNTS {
  label 'bigmem'
  input:
    path genome
    path sorted_bams
  output:
    path "merged.junc.bed", emit: junc_bed
  script:
  """
  for b in ${sorted_bams}; do
    ${params.tools.samtools} view \$b | perl ${params.eviann_src}/compute_junction_counts.pl ${genome} > \$b.junc.bed.tmp
  done
  cat *.junc.bed.tmp \
    | perl -F'\\t' -ane '{\$count{"\$F[0]\t\$F[1]\t\$F[2]\t\$F[5]"}+=\$F[4];}END{foreach \$j(keys %count){@f=split(/\t/,\$j);print "\$f[0]\t\$f[1]\t\$f[2]\tJUNC\t\$count{\$j}\t\$f[3]\n"}}' \
    | sort -k1,1 -k2,3n -S 10% > merged.junc.bed
  """
}
