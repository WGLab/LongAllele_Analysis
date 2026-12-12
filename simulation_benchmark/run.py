#!/usr/bin/env python3
"""Run the bundled simulation code; every generated file stays under work_dir."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage', choices=['check', 'train', 'base', 'truth', 'reads', 'align', 'assignments', 'longallele', 'longcallr', 'clair3rna', 'hapcut2', 'isolaser', 'all'])
    p.add_argument('--config', default=str(ROOT / 'settings.json'))
    p.add_argument('--arm', choices=['ase', 'ase_scan', 'astu', 'actv'], default='ase')
    p.add_argument('--run', help='Run one dataset; default: all runs of the selected arm')
    p.add_argument('--plan', action='store_true', help='Print commands without executing them')
    args = p.parse_args()
    settings_path = Path(args.config).resolve()
    cfg = json.loads(settings_path.read_text())
    def path(key):
        v = Path(cfg[key]).expanduser()
        return v.resolve() if v.is_absolute() else (settings_path.parent / v).resolve()
    work = path('work_dir'); base = work / 'base'; arm = work / args.arm
    n = str(cfg.get('threads', 16))
    def exe(name):
        value = cfg.get('executables', {}).get(name, [name])
        return value if isinstance(value, list) else [value]
    def run(command, stdout=None):
        command = [str(x) for x in command]
        print(shlex.join(command) + (f' > {shlex.quote(str(stdout))}' if stdout else ''), flush=True)
        if args.plan: return
        with open(work / 'commands.log', 'a') as log:
            log.write(shlex.join(command) + '\n')
        if stdout:
            with open(stdout, 'wb') as handle:
                subprocess.run(command, cwd=ROOT, check=True, stdout=handle)
        else:
            subprocess.run(command, cwd=ROOT, check=True)
    def module(name, *params, engine='python'):
        run(exe(engine) + ['-m', name] + list(params))
    def mkdir(d):
        if not args.plan: d.mkdir(parents=True, exist_ok=True)
    def copy(src, dst):
        if args.plan: print(f'copy {src} -> {dst}')
        else:
            dst.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(src, dst)
    stages = ['train', 'base', 'truth', 'reads', 'align', 'assignments', 'longallele', 'longcallr', 'clair3rna', 'hapcut2', 'isolaser'] if args.stage == 'all' else [args.stage]
    if args.stage == 'check':
        missing = []
        for key in ['hg005_cdna_bam','reference_fasta','annotation_gtf','training_reference_fasta','training_annotation_gtf','truth_vcf','confident_bed']:
            f = path(key); ok = f.is_file()
            print(('OK ' if ok else 'MISSING ') + key + ': ' + str(f))
            if not ok: missing.append(key)
        for name, command in cfg['executables'].items():
            command = command if isinstance(command,list) else [command]
            if not shutil.which(command[0]): missing.append(name); print('MISSING executable: '+name)
        raise SystemExit(bool(missing))
    import yaml
    config_names = {'ase':'sim_config.yaml','ase_scan':'sim_config_ase_scan.yaml','astu':'sim_config_astu.yaml','actv':'sim_config_actv.yaml'}
    sim = yaml.safe_load((ROOT/'simulation'/config_names[args.arm]).read_text())
    if args.arm == 'ase': runs = list(sim['runs'])
    elif args.arm == 'ase_scan': runs = ['a20','a40']
    elif args.arm == 'astu': runs = ['astu_null','astu_mid','astu_high']
    else: runs = [k for k in sim['runs'] if k.startswith('actv_')]
    if args.run:
        if args.run not in runs: p.error(f'{args.run} is not in {args.arm}: {runs}')
        runs = [args.run]
    mkdir(work); mkdir(base); mkdir(arm); mkdir(work/'model')
    sim['engines']['ont']['profile'] = str(work/'model/hg005_cdna')
    sim['engines']['ont']['simulator'] = cfg.get('nanosim_simulator', 'simulator.py')
    if 'astu_arm' in sim:
        sim['astu_arm']['manifest_path'] = str(work/'ase/gene_manifest_final.csv')
    if 'celltype' in sim:
        sim['celltype']['cells_manifest_path'] = str(work/'ase/cell_manifest_dnull.csv')
        sim['celltype']['roster_path'] = str(ROOT/'simulation/rosters/cell_type_roster.csv')
    runtime = arm/'config.yaml'
    if not args.plan: runtime.write_text(yaml.safe_dump(sim,sort_keys=False))
    ref=path('reference_fasta'); gtf=path('annotation_gtf')
    for stage in stages:
        if stage == 'train':
            run(exe('samtools')+['fastq','-@',n,path('hg005_cdna_bam')], work/'hg005.fastq')
            # Match the existing characterization script: first 500,000 FASTQ records.
            if not args.plan:
                with open(work/'hg005.fastq','rb') as src, open(work/'training.fastq','wb') as dst:
                    for i,line in enumerate(src):
                        if i == 2000000: break
                        dst.write(line)
            run(exe('gffread')+['-w',work/'training_transcripts.fa','-g',path('training_reference_fasta'),path('training_annotation_gtf')])
            run(exe('read_analysis.py')+['transcriptome','-i',work/'training.fastq','-rg',path('training_reference_fasta'),'-rt',work/'training_transcripts.fa','-annot',path('training_annotation_gtf'),'-a','minimap2','--fastq','-t',n,'-o',work/'model/hg005_cdna'])
        elif stage == 'base':
            module('simulation.s01_build_diploid_genome','--config',runtime,'--vcf',path('truth_vcf'),'--ref-fasta',ref,'--gtf',gtf,'--confident-bed',path('confident_bed'),'--sample','HG005','--out-dir',base)
            for hap in ['A','B']:
                module('simulation.s02_build_hap_transcriptome','--config',runtime,'--gtf',gtf,'--hap-fasta',base/f'G_{hap}.fa','--chain',base/f'ref_to_hap{hap}.chain','--hap',hap,'--out-dir',base)
            module('simulation.s03_precompute','--truth-snv',base/'truth_snv.csv','--exon-maps-dir',base,'--out-dir',base)
        elif stage == 'truth':
            if args.arm == 'ase':
                module('simulation.s03_sample_genes','--config',runtime,'--precompute',base/'gene_precompute.csv','--isoform-counts',ROOT/'inputs/isoform_counts.csv','--depth-table',ROOT/'inputs/depth_table.csv','--out-dir',arm)
                gene_map=arm/'gene_manifest.csv'
            else: gene_map=work/'ase/gene_manifest_final.csv'
            # ASTU's existing validation requires all three truth runs together.
            truth_runs=['astu_null','astu_mid','astu_high'] if args.arm=='astu' else runs
            module('simulation.s04_generate_truth_manifest','--config',runtime,'--gene-map',gene_map,'--out-dir',arm,'--runs',','.join(truth_runs))
        else:
            for name in runs:
                read_dir=arm/f'reads/{name}'; mkdir(read_dir)
                fq=read_dir/f'reads_{name}_ont_R.fastq'
                ledger=read_dir/f'read_realization_{name}_ont_R.parquet'
                bam=read_dir/'reads.bam'; aligned=read_dir/'aligned.bam'
                upstream=arm/f'upstream/{name}'
                mapping=upstream/'auxillary/all_read_isoform_exon_mapping.tsv'
                result=arm/f'results/{name}'; mkdir(result)
                if stage == 'reads':
                    module('simulation.s05_realize_reads','--config',runtime,'--run',name,'--platform','ont','--panel','R','--engine','nanosim','--molecules',arm/f'molecule_manifest_{name}.parquet','--transcriptome-dir',base,'--truth-snv',base/'truth_snv_annotated.csv','--gene-map',arm/'gene_manifest_final.csv','--out-dir',read_dir,engine='nanosim_python')
                elif stage == 'align':
                    sam=read_dir/'aligned.sam'
                    run(exe('minimap2')+['-ax','splice','-t',n,ref,fq],sam)
                    run(exe('samtools')+['sort','-@',n,'-o',aligned,sam])
                    run(exe('samtools')+['index',aligned])
                    module('simulation.s06_align_and_tag','--config',runtime,'--in-bam',aligned,'--ledger',ledger,'--out-bam',bam)
                    run(exe('samtools')+['index',bam])
                elif stage == 'assignments':
                    mkdir(mapping.parent)
                    module('simulation.tools.make_truth_read_mapping','--bam',bam,'--molecules',arm/f'molecule_manifest_{name}.parquet','--gene-map',arm/'gene_manifest_final.csv','--run',name,'--out',mapping)
                    copy(ROOT/'vendor/SCOTCH/data/geneStructureInformation.pkl',upstream/'reference/geneStructureInformation.pkl')
                    if not args.plan:
                        import csv
                        with open(arm/'gene_manifest_final.csv') as handle:
                            genes = sorted({row['gene_id'] for row in csv.DictReader(handle)})
                        (upstream/'genes.txt').write_text('\n'.join(genes)+'\n')
                elif stage == 'longallele':
                    out=result/'longallele'
                    common=['--scotch_target',upstream,'--bam_path',bam,'--ref_fasta_path',ref,'--output_folder',out,'--platform','ont-cdna','--setting','clf','--gene_subset_path',upstream/'genes.txt','--prefix','simulation','--n_jobs','1','--job_index','0']
                    for step in range(1,6):
                        extras=['--fast_pileup'] if step==1 else ['--n_workers',n]
                        if step==3: extras+=['--step3_backend','loky','--gtf_path',gtf]
                        run(exe('python')+[ROOT/'src/longallele.py','--task',f'step{step}']+common+extras)
                elif stage == 'longcallr':
                    out=result/'longcallr'; mkdir(out)
                    run(exe('longcallR')+['-b',bam,'-f',ref,'-p','ont-cdna','-t',n,'-o',out/'calls'])
                elif stage == 'clair3rna':
                    run(exe('run_clair3_rna')+['-B',bam,'-R',ref,'-o',result/'clair3rna','-t',n,'-p','ont_r10_dorado_cdna'])
                elif stage == 'hapcut2':
                    out=result/'hapcut2'; mkdir(out); vcf=out/'heterozygous_snvs.vcf'
                    run(exe('bcftools')+['view','-v','snps','-g','het',result/'clair3rna/output.vcf.gz','-O','v','-o',vcf])
                    run(exe('extractHAIRS')+['--ONT','1','--bam',bam,'--VCF',vcf,'--ref',ref,'--out',out/'fragments'])
                    run(exe('HAPCUT2')+['--fragments',out/'fragments','--VCF',vcf,'--output',out/'haplotypes','--outvcf','1'])
                elif stage == 'isolaser':
                    out=result/'isolaser'; mkdir(out); mkdir(out/'transcript_db')
                    run(exe('python')+[ROOT/'scripts/prepare_isolaser.py','--gtf',gtf,'--mapping',mapping,'--out',out])
                    run(exe('bgzip')+['-c',out/'genes.gtf'],out/'genes.gtf.gz')
                    run(exe('tabix')+['-p','gff',out/'genes.gtf.gz'])
                    run(exe('isolaser_extract_exon_parts')+['-g',out/'genes.gtf.gz','-o',out/'transcript_db'])
                    run(exe('isolaser_annotate')+['-b',bam,'-a',out/'read_isoform_mapping.tsv','-g',out/'genes.gtf.gz','-o',out/'annotated.bam'])
                    run(exe('samtools')+['sort','-@',n,'-o',out/'annotated.sorted.bam',out/'annotated.bam'])
                    run(exe('samtools')+['index',out/'annotated.sorted.bam'])
                    run(exe('isolaser')+['-b',out/'annotated.sorted.bam','-o',out/'calls','-t',out/'transcript_db','-f',ref,'-n',n,'--platform','Nanopore'])
                    run(exe('isolaser_filter')+['-m',out/'calls.mi_summary.tab','-o',out/'calls.mi_summary.filtered.tab'])

if __name__ == '__main__': main()
