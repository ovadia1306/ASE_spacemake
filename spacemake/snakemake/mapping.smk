import tempfile
import uuid
import os
from spacemake.map_strategy import *

# --- Data Lookups ---
MAP_RULES_LKUP = map_data['MAP_RULES_LKUP']
BAM_SYMLINKS = map_data['BAM_SYMLINKS']
INDEX_FASTA_LKUP = map_data['INDEX_FASTA_LKUP']
STAR_FINAL_LOG_SYMLINKS = map_data['STAR_FINAL_LOG_SYMLINKS']

register_module_output_hook(get_mapped_BAM_output, "mapping.smk")

#####################################
#### snakemake string templates #####
#####################################

ubam_input = "unaligned_bc_tagged.polyA_adapter_trimmed.corrected"
final_target = "final.polyA_adapter_trimmed"

default_BT2_MAP_FLAGS = (
    " --local"
    " -L 10 -D 30 -R 30"
    " --ignore-quals"
    " --score-min=L,0,1.5"
)

default_STAR_MAP_FLAGS = (
    " --genomeLoad LoadAndKeep"
    " --limitBAMsortRAM 5000000000"
    " --outSAMprimaryFlag AllBestScore"
    " --outSAMattributes All"
    " --outSAMunmapped Within"
    " --outStd BAM_Unsorted"
    " --outSAMtype BAM Unsorted"
    " --limitOutSJcollapsed 5000000"
)

#####################################
#### Helper Functions           #####
#####################################

def is_paired_end(project_id, sample_id):
    row = project_df.df.loc[(project_id, sample_id)].to_dict()
    flavor_d = project_df.config.get_variable("barcode_flavors", name=row['barcode_flavor'])
    pe = flavor_d.get('paired_end', 'single-end')
    return pe != 'single-end'

def get_star_flag(flag, default_strategy="STAR:genome:final"):
    out_files = []
    for index, row in project_df.df.iterrows():
        map_strategy = getattr(row, "map_strategy", default_strategy)
        map_rules, _ = mapstr_to_targets(map_strategy, left=ubam_input, final=final_target)
        is_merged = project_df.get_metadata("is_merged", project_id=index[0], sample_id=index[1])
        if is_merged:
            continue
        for mr in map_rules:
            if mr.mapper == "STAR":
                out_files += expand(flag, species=row.species, ref_name=mr.ref_name)
    return sorted(set(out_files))

def get_species_reference_info(species, ref):
    refs_d = project_df.config.get_variable("species", name=species)
    return refs_d[ref]

def get_reference_attr_from_wc(wc, attr):
    d = get_species_reference_info(wc.species, wc.ref_name)
    return d[attr]

def get_map_rule(wc):
    output = wc_fill(mapped_bam, wc)
    return map_data['MAP_RULES_LKUP'][output]

def get_map_inputs(wc, mapper="STAR"):
    wc = dotdict(wc.items())
    wc.mapper = mapper
    mr = get_map_rule(wc)
    d = {
        'bam' : mr.input_path,
        'index_file' : mr.map_index_file,
    }
    if hasattr(mr, "ann_final"):
        d['annotation'] = mr.ann_final
    return d

def get_map_params(wc, output, mapper="STAR"):
    wc = dotdict(wc.items())
    wc.mapper = mapper
    mr = get_map_rule(wc)
    
    # --- ASE Logic ---
    # Injects WASP filtering and VCF path if enabled in config
    ase_flags = ""
    if mapper == "STAR" and config.get("ASE_aware", False):
        vcf = config.get("vcf_path", "")
        if vcf:
            ase_flags = f" --varVCFfile {vcf} --waspOutputMode SAMtag"
    
    ref = species_reference_sequence.format(species=mr.species, ref_name=mr.ref_name)
    annotation_cmd = f"samtools view --no-PG -F4 --threads=4 -Ch -T {ref} /dev/stdin > {output.bam}"
    
    if hasattr(mr, "ann_final"):
        ann = mr.ann_final
        if ann and ann.lower().endswith(".gtf"):
            annotation_cmd =  (
                "samtools view --no-PG -F4 --threads=2 -buh | "
                f"{dropseq_tools}/TagReadWithGeneFunction I=/dev/stdin O=/dev/stdout COMPRESSION_LEVEL=0 ANNOTATIONS_FILE={mr.ann_final} | "
                f"samtools view --no-PG --threads=4 -T {ref} -C /dev/stdin -o {mr.out_path}"
            )

    return {
        'annotation_cmd' : annotation_cmd,
        'annotation' : mr.ann_final,
        'index' : mr.map_index_param,
        'flags' : mr.map_flags + ase_flags, # Merge original strategy flags with ASE flags
    }

##############################################################################
#### Snakemake rules for mapping, symlinks, and mapping-index generation #####
##############################################################################

ruleorder: map_reads_bowtie2 > map_reads_STAR > symlinks
ruleorder: symlink_final_log > map_reads_STAR

rule symlinks:
    input: lambda wc: BAM_SYMLINKS.get(wc_fill(linked_bam, wc),f"NO_BAM_SYMLINKS_for_{wc_fill(linked_bam, wc)}")
    output: linked_bam
    params: rel_input=lambda wildcards, input: os.path.basename(input[0])
    shell: "ln -s {params.rel_input} {output}"

rule symlink_final_log:
    input: lambda wc: STAR_FINAL_LOG_SYMLINKS[wc_fill(star_log_file, wc)]
    output: star_log_file
    params: rel_input=lambda wildcards, input: os.path.basename(input[0])
    shell: "ln -s {params.rel_input} {output}"

rule map_reads_bowtie2:
    input: unpack(lambda wc: get_map_inputs(wc, mapper='bowtie2'))
    output:
        bam=bt2_mapped_bam,
        ubam=bt2_unmapped_bam
    log: bt2_mapped_bam + ".log"
    params: auto = lambda wc, output: get_map_params(wc, output, mapper='bowtie2')
    threads: 32 
    shell:
        "samtools view -f 4 {input.bam} | "
        "samtools view --no-PG --threads=2 -Sbu | "
        "bowtie2 -p {threads} --reorder --mm -x {params.auto[index]} -b /dev/stdin --preserve-tags "
        "{params.auto[flags]} 2> {log} | "
        "python {repo_dir}/scripts/splice_bam_header.py --in-ubam {input.bam} | "
        "tee >( {params.auto[annotation_cmd]} ) | "
        "samtools view -f 4 --threads=4 -Ch --no-PG > {output.ubam}"

rule map_reads_STAR:
    input: unpack(get_map_inputs)
    output:
        bam=star_mapped_bam,
        ubam=star_unmapped_bam,
        log=star_target_log_file,
    threads: 16
    params:
        auto=get_map_params,
        tmp_dir = star_tmp_dir,
        star_prefix = star_prefix
    shell:
        "STAR {params.auto[flags]}"
        " --genomeDir {params.auto[index]}"
        " --genomeLoad LoadAndKeep"
        " --readFilesIn {input.bam}"
        " --readFilesCommand samtools view -f 4"
        " --readFilesType SAM SE"
        " --outFileNamePrefix {params.star_prefix}"
        " --runThreadN {threads}"
        " | python {repo_dir}/scripts/splice_bam_header.py --in-ubam {input.bam}"
        " | tee >( {params.auto[annotation_cmd]} ) "
        " | samtools view -f 4 --threads=4 -Ch > {output.ubam}"
        "; rm -rf {params.tmp_dir}"

# --- Index Generation & Cleanup Rules ---

rule prepare_species_reference_sequence:
    input: lambda wc: get_reference_attr_from_wc(wc, 'sequence')
    output: species_reference_sequence
    run:
        if input[0].endswith('.fa.gz'):
            shell('unpigz -c {input} > {output}')
        else:
            shell('ln -sr {input} {output}')

rule prepare_species_reference_annotation:
    input: lambda wc: get_reference_attr_from_wc(wc, 'annotation')
    output: species_reference_annotation
    run:
        if input[0].endswith('.gtf.gz'):
            shell('unpigz -c {input} > {output}')
        else:
            shell('ln -sr {input} {output}')

rule create_star_index:
    input:
        sequence=species_reference_sequence,
        annotation=species_reference_annotation
    output:
        index_dir=directory(star_index),
        index_file=star_index_file
    threads: 12
    shell:
        "mkdir -p {output.index_dir}; "
        "STAR --runMode genomeGenerate --runThreadN {threads} --genomeDir {output.index_dir} "
        "--genomeFastaFiles {input.sequence} --sjdbGTFfile {input.annotation}"

rule unload_STAR_indices_group:
    input: bams = ancient(get_mapped_BAM_output(project_df))
    output: temp(touch(star_index_unloaded))
    params:
        log_dir=lambda wc: expand(star_index_log_location, ref_name=wc.ref_name, species=wc.species),
        index_dir = lambda wc: map_data["STAR_INDICES"][(wc.species, wc.ref_name)]
    shell:
        "STAR --genomeLoad Remove --genomeDir {params.index_dir} --outFileNamePrefix {params.log_dir}/ "
        "|| echo 'Shared memory already clear'"
