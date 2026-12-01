#!/usr/bin/env python3

import argparse
import concurrent.futures
import logging
import os
import sys
import threading

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "src"))
from syndiv_pipeline.common import (LogFormatter, log_header, log_progress, log_resources, log_stage, logger, make_dir, open_text, read_config,
                                    read_metadata, run_cmd)


def parse_args(metadata):
    """Parse the command line, check the numeric options and make the input and output paths absolute."""
    parser = argparse.ArgumentParser(
        description=f"{metadata['name']}: {metadata['description']}\n"
                    f"Aligns each genome to the reference (nucmer, SyRI) and writes the SynDiv config file.\n\n"
                    f"Version: {metadata['version']}\n"
                    f"Date: {metadata['build_date']}\n"
                    f"Author: {metadata['author']}\n"
                    f"Contact: {metadata['email']}",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", action="version", version=metadata["version"])
    input_option = parser.add_argument_group(title="Input Files")
    input_option.add_argument("-r", "--refgenome", dest="refgenome", metavar="FILE", help="reference FASTA", type=str, required=True)
    input_option.add_argument("-c", "--config", dest="config", metavar="FILE", help="genome config file: sample and genome per line (tab-separated)", type=str, required=True)
    input_option.add_argument("-o", "--out", dest="out", metavar="FILE", help="output SynDiv config file [%(default)s]", type=str, required=False, default="SynDiv.config")
    parallel_option = parser.add_argument_group(title="parallel")
    parallel_option.add_argument("--jobs", dest="jobs", metavar="INT", help="genomes aligned in parallel [%(default)s]", type=int, default=3)
    parallel_option.add_argument("--threads", dest="threads", metavar="INT", help="threads used by nucmer [%(default)s]", type=int, default=10)
    args = parser.parse_args()
    for option, value in (("--threads", args.threads), ("--jobs", args.jobs)):
        if value < 1:
            parser.error(f"{option} {value}: must be at least 1.")
    args.refgenome = os.path.abspath(args.refgenome)
    args.config = os.path.abspath(args.config)
    args.out = os.path.abspath(args.out)
    return args


def read_chromosomes(refgenome):
    """Return the sequence names (first header word) of the plain or gzip reference FASTA."""
    with open_text(refgenome) as f:
        chromosomes = [line[1:].strip().split()[0] for line in f if line.startswith(">")]
    logger.info(f"  - Chromosomes: {len(chromosomes):,}")
    return chromosomes


def read_genomes(config):
    """Read the two-column config into {sample: genome} (paths absolute); raise on a repeated or reserved ('reference') sample name or a missing or empty genome."""
    genomes = {}
    for sample, genome in read_config(config, 2):
        if sample in genomes:
            raise ValueError(f"'{config}': sample '{sample}' is listed twice.")
        if sample == "reference":
            raise ValueError(f"'{config}': the sample name 'reference' is reserved for the reference genome; please rename it.")
        genomes[sample] = os.path.abspath(genome)
        if not (os.path.isfile(genomes[sample]) and os.path.getsize(genomes[sample]) > 0):
            raise ValueError(f"'{genomes[sample]}': file does not exist or is empty.")
    logger.info(f"  - Samples: {len(genomes):,}")
    return genomes


def plain_fasta(fasta, work_dir, name):
    """Return a FASTA that nucmer and SyRI can read: a gzip one is first decompressed to <work_dir>/<name>.fa."""
    if not fasta.endswith(".gz"):
        return fasta
    plain = os.path.join(work_dir, f"{name}.fa")
    run_cmd(f"gzip -dc {fasta} > {plain}")
    return plain


def align_genome(refgenome, sample, genome, chromosomes, threads, work_dir, stop):
    """Align one genome to the reference with nucmer, write show-aligns per chromosome and run SyRI; return the .aligns and .syri.out files. Once stop is set, no further command starts."""
    try:
        if stop.is_set():
            return None
        genome = plain_fasta(genome, work_dir, sample)
        commands = [
            f"nucmer -l 40 -g 90 -c 100 -b 200 -t {threads} -p {sample} {refgenome} {genome}",
            f"delta-filter -1 -i 90 -l 100 {sample}.delta 1>{sample}.filter.delta",
            f"show-coords -THrd {sample}.filter.delta 1>{sample}.coords",
        ]
        commands += [f"show-aligns -r {sample}.filter.delta {chromosome} {chromosome} 1>{sample}.{chromosome}.aligns" for chromosome in chromosomes]
        commands.append(f"cat {' '.join(f'{sample}.{chromosome}.aligns' for chromosome in chromosomes)} > {sample}.aligns")
        commands.append(f"syri -c {sample}.coords -d {sample}.filter.delta -r {refgenome} -q {genome} --nc 5 --all --prefix {sample}.")
        for cmd in commands:
            if stop.is_set():
                return None
            run_cmd(cmd, cwd=work_dir)
        outputs = os.path.join(work_dir, f"{sample}.aligns"), os.path.join(work_dir, f"{sample}.syri.out")
        for path in outputs:
            if not (os.path.isfile(path) and os.path.getsize(path) > 0):
                raise RuntimeError(f"'{path}': missing or empty after the alignment of '{sample}'.")
        return outputs
    except BaseException:
        stop.set()  # before this thread takes the next queued genome
        raise


def align_genomes(args, refgenome, genomes, chromosomes, work_dir):
    """Align every genome to the reference (--jobs genomes at once); return {sample: (aligns, syri.out)} in config order. On a failure, queued genomes are dropped and running ones stop after their current command."""
    stop = threading.Event()
    executor = concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs)
    futures = {sample: executor.submit(align_genome, refgenome, sample, genome, chromosomes, args.threads, work_dir, stop)
               for sample, genome in genomes.items()}
    try:
        for done, future in enumerate(concurrent.futures.as_completed(futures.values()), 1):
            future.result()
            log_progress(done, len(futures))
        return {sample: future.result() for sample, future in futures.items()}
    except BaseException:
        stop.set()
        running = sum(future.running() for future in futures.values())
        if running:
            logger.warning(f"Stopping: waiting for the current command of {running:,} running alignment(s) to finish ...")
        raise
    finally:
        for future in futures.values():  # Python 3.8 has no shutdown(cancel_futures=True)
            future.cancel()
        executor.shutdown()


def main():
    """Build the SynDiv config file: align each genome to the reference with nucmer and call SyRI."""
    metadata = read_metadata()
    args = parse_args(metadata)
    handler = logging.StreamHandler()
    handler.setFormatter(LogFormatter())
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    log_header(metadata)
    try:
        for path in (args.refgenome, args.config):
            if not os.path.exists(path):
                raise RuntimeError(f"'{path}': no such file or directory.")

        log_stage("Reading the reference chromosome names ...")
        chromosomes = read_chromosomes(args.refgenome)

        log_stage("Reading the configuration file ...")
        genomes = read_genomes(args.config)

        log_stage("Aligning the genomes to the reference (nucmer, SyRI) ...")
        work_dir = make_dir(os.path.join(os.getcwd(), "nucmer_syri"))
        refgenome = plain_fasta(args.refgenome, work_dir, "reference")  # 'reference' is not a sample name
        outputs = align_genomes(args, refgenome, genomes, chromosomes, work_dir)

        with open(args.out, "w") as f:
            f.writelines(f"{sample}\t{genomes[sample]}\t{aligns}\t{syri}\n" for sample, (aligns, syri) in outputs.items())
        log_stage("Results ...")
        logger.info(f"  - Configuration: {args.out}")
    except KeyboardInterrupt:
        logger.error("Interrupted.")
        sys.exit(130)
    except Exception as error:
        message = str(error) if isinstance(error, (RuntimeError, ValueError)) else f"{type(error).__name__}: {error}"
        for line in message.split("\n"):
            logger.error(line)
        sys.exit(1)
    log_resources()


if __name__ == "__main__":
    main()
