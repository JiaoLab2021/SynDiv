"""Align the non-syntenic regions of sample pairs (minimap2, SyRI synteny) and write one *.syn.out file per pair."""

import functools
import gc
import glob
import itertools
import multiprocessing
import os

import pandas as pd

from syndiv_pipeline import syri_syn
from syndiv_pipeline.common import log_progress, logger, make_dir, open_text, run_cmd


def read_no_syn(no_syn_file):
    """Read the 'SynDiv_c no_syn' output (plain or gzip) into column-wise (rows with over 80% of the samples) and row-wise {chr_start: {sample: [chr:start-end]}} dicts."""
    ali_loci_dict = {}  # map<chr+"_"+start, map<sample, vector<chr:start-end> > >
    sample_num = 0
    with open_text(no_syn_file) as f:
        for infos in f:
            infos_list = infos.strip().split()
            if len(infos_list) - 2 > sample_num:
                sample_num = len(infos_list) - 2

            # Skip rows with a single sample
            if len(infos_list) <= 3:
                continue

            chr_tmp = infos_list[0]
            key_tmp = f"{infos_list[0]}_{infos_list[1]}"
            ali_loci_dict[key_tmp] = {}
            for info in infos_list[2:]:
                info_list = info.strip().split(":")
                ali_loci_dict[key_tmp][info_list[0]] = [f"{chr_tmp}:{loci}" for loci in info_list[1].split(";") if len(loci.split("-")) == 2]

    threshold = sample_num * 0.8
    long_ali_loci_dict = {k: v for k, v in ali_loci_dict.items() if len(v) > threshold}
    short_ali_loci_dict = {k: v for k, v in ali_loci_dict.items() if len(v) <= threshold}
    return long_ali_loci_dict, short_ali_loci_dict


def split_loci(short_ali_loci_dict):
    """Split the row-wise loci in file order into chunks of 15, 50 (over 5,000 loci) or 100 (over 10,000 loci)."""
    dict_length = len(short_ali_loci_dict)
    chunk_size = 100 if dict_length > 10000 else 50 if dict_length > 5000 else 15
    items = list(short_ali_loci_dict.items())
    return [dict(items[left:left + chunk_size]) for left in range(0, dict_length, chunk_size)]


def index_genomes(genomes):
    """Build the samtools faidx index of every genome that has none."""
    for genome in genomes.values():
        if not os.path.exists(f"{genome}.fai"):
            run_cmd(f"samtools faidx {genome}")


def extract_sequences(genome, key1, value2, output_file_name):
    """Write the regions of one sample at a locus as one FASTA record named after the locus chromosome; return the chromosome and {start: end}."""
    loci_map = {}
    for idx1, loci in enumerate(value2):
        # Check the region format (chr1:257130-257225)
        if ":" not in loci or "-" not in loci:
            raise ValueError(f"Incorrect region '{loci}' in the no_syn file.")
        chromosome = loci.split(":")[0]

        # The first region writes the FASTA header (the locus key is <chr>_<start>; chr may contain '_')
        header = f'echo ">{key1.rsplit("_", 1)[0]}" > {output_file_name} && ' if idx1 == 0 else ""
        run_cmd(f"{header}samtools faidx {genome} {loci} | tail -n +2 >> {output_file_name}", echo=False)

        lociList = loci.split(":")[1].split("-")
        loci_map[int(lociList[0])] = int(lociList[1])
    return chromosome, loci_map


def align_pair(args, filename1, filename2, alignment_file_name, ref_start_tmp_list, ref_end_tmp_list, ref_len_tmp_list):
    """Align the sequences of two samples with minimap2 and return their syntenic coordinates on sample 1."""
    run_cmd(f"minimap2 -ax asm5 --eqx {filename1} {filename2} -o {alignment_file_name}", echo=False)
    if not os.path.isfile(alignment_file_name):
        raise RuntimeError(f"minimap2 finished without writing {alignment_file_name}")
    return find_syn(args, ref_start_tmp_list, ref_end_tmp_list, ref_len_tmp_list, alignment_file_name)


def find_syn(args, ref_start_tmp_list, ref_end_tmp_list, ref_len_tmp_list, alignment_file_name):
    """Find the syntenic alignments in a minimap2 SAM and move them from the concatenated regions back to sample 1 coordinates."""
    # ["aStart","aEnd","bStart","bEnd","aLen","bLen","iden","aDir","bDir","aChr","bChr", 'cigar']
    synpd = pd.DataFrame()

    try:
        synDatas = syri_syn.main(args, alignment_file_name)
    except Exception as error:
        raise RuntimeError(f"'{alignment_file_name}': {type(error).__name__}: {error}") from error
    if not args.debug:
        os.remove(alignment_file_name)
    if synDatas.empty:
        return synpd
    if args.debug:
        logger.debug(f"Syntenic alignments in '{alignment_file_name}':\n{synDatas}")

    idxTmp = 0  # index of the current region
    preLenTmp = 0  # total length of the regions before the current one
    thisLenTmp = ref_len_tmp_list[0]  # total length up to and including the current region
    for index, row in synDatas.iterrows():
        try:
            synDataTmp1 = synDatas.iloc[[index]].copy()
            if args.debug:
                logger.debug(f"Alignment {index}:\n{synDataTmp1}")

            # Skip empty and reverse alignments
            if synDataTmp1.empty or synDataTmp1.iloc[0, 7] == -1 or synDataTmp1.iloc[0, 8] == -1:
                continue

            while idxTmp < len(ref_len_tmp_list):
                # Move to the region holding the alignment start
                while synDataTmp1.iloc[0, 0] > thisLenTmp and idxTmp < len(ref_len_tmp_list):
                    idxTmp += 1
                    preLenTmp = sum(ref_len_tmp_list[:idxTmp])
                    if idxTmp + 1 < len(ref_len_tmp_list):
                        thisLenTmp = sum(ref_len_tmp_list[:idxTmp + 1])
                    else:
                        thisLenTmp = sum(ref_len_tmp_list)

                # Inside one region
                if synDataTmp1.iloc[0, 0] >= preLenTmp and synDataTmp1.iloc[0, 1] <= thisLenTmp:
                    synDataTmp1.iloc[0, 0] += ref_start_tmp_list[idxTmp] - 1 - preLenTmp
                    synDataTmp1.iloc[0, 1] += ref_start_tmp_list[idxTmp] - 1 - preLenTmp
                    synpd = pd.concat([synpd, synDataTmp1], ignore_index=True)
                    if args.debug:
                        logger.debug(f"In region {idxTmp}, on sample 1 coordinates:\n{synDataTmp1}")
                    break
                # Spans two regions: keep the part in the current region and go on with the rest
                else:
                    synDataTmp2 = synDataTmp1.copy()
                    synDataTmp2.iloc[0, 0] += ref_start_tmp_list[idxTmp] - 1 - preLenTmp
                    synDataTmp2.iloc[0, 1] = ref_end_tmp_list[idxTmp]
                    synpd = pd.concat([synpd, synDataTmp2], ignore_index=True)
                    if args.debug:
                        logger.debug(f"Part in region {idxTmp}, on sample 1 coordinates:\n{synDataTmp2}")
                    synDataTmp1.iloc[0, 0] = thisLenTmp + 1
        except (KeyError, IndexError) as e:
            logger.warning(f"{alignment_file_name}: alignment {index} lies outside the extracted regions ({type(e).__name__}: {e}); it is skipped")
            continue
    return synpd


def align_rows(args, genomes, work_dir, loci):
    """Align the sample pairs of each locus in turn, skipping pairs already known (non-)syntenic through a shared sample; return [(locus, {sample1: {sample2: synpd}})]."""
    loci_sample1_sample2_synpd_list = []
    for key1, value1 in loci.items():
        sample1_sample2_synpd = {}  # map<sample1, map<sample2, pd.DataFrame()> >

        # ------ Extract sequences ------
        file_name_map = {key2: os.path.join(work_dir, f"{key1}_{key2}.fa") for key2 in value1}
        file_name_loc_map = {}  # map<sample, map<start, end> >
        for key2, value2 in value1.items():
            chromosome, file_name_loc_map[key2] = extract_sequences(genomes[key2], key1, value2, file_name_map[key2])
        sample_list = list(value1.keys())

        # ------ minimap2 + syri ------
        syn_sample_dict = {}  # map<sample1, map<sample2, 0/1> >   0->noSyn  1->Syn
        for idx1, sample1 in enumerate(sample_list):
            synSampleList = []  # samples syntenic with sample1
            noSynSampleList = []  # samples non-syntenic with sample1
            ref_start_tmp_list = list(file_name_loc_map[sample1].keys())
            ref_end_tmp_list = list(file_name_loc_map[sample1].values())
            ref_len_tmp_list = [abs(value3 - key3 + 1) for key3, value3 in file_name_loc_map[sample1].items()]
            if args.debug:
                logger.debug(f"Regions of {sample1} at {key1}: starts {ref_start_tmp_list}, ends {ref_end_tmp_list}, lengths {ref_len_tmp_list}")

            for sample2 in sample_list[idx1 + 1:]:
                qryLenSum = sum(abs(value3 - key3 + 1) for key3, value3 in file_name_loc_map[sample2].items())

                # A known pair: 1 = syntenic (take the regions of sample1 as aligned), 0 = non-syntenic (skip)
                if sample2 in syn_sample_dict.get(sample1, {}):
                    if syn_sample_dict[sample1][sample2] == 1:
                        listSize = len(ref_start_tmp_list)
                        sample1_sample2_synpd.setdefault(sample1, {})[sample2] = pd.DataFrame({
                            'aStart': ref_start_tmp_list,
                            'aEnd': ref_end_tmp_list,
                            'bStart': [1]*listSize,
                            'bEnd': [1]*listSize,
                            'aLen': ref_len_tmp_list,
                            'bLen': [1]*listSize,
                            'iden': [100]*listSize,
                            'aDir': [1]*listSize,
                            'bDir': [1]*listSize,
                            'aChr': [chromosome]*listSize,
                            'bChr': [chromosome]*listSize})
                    continue

                alignment_file_name = os.path.join(work_dir, f"{key1}_{sample1}_{sample2}.sam")
                synpd = align_pair(args, file_name_map[sample1], file_name_map[sample2], alignment_file_name,
                                   ref_start_tmp_list, ref_end_tmp_list, ref_len_tmp_list)
                if synpd.empty:
                    noSynSampleList.append(sample2)
                    continue
                sample1_sample2_synpd.setdefault(sample1, {})[sample2] = synpd

                # The aligned query fraction decides whether later pairs through sample1 can be skipped
                alignRatio = float(synpd['bLen'].sum())/max(qryLenSum, 1)
                if alignRatio >= args.synRatio:
                    synSampleList.append(sample2)
                elif alignRatio <= args.nosynRatio:
                    noSynSampleList.append(sample2)

            # Samples syntenic with sample1 are syntenic with each other and non-syntenic with its non-syntenic samples
            for idx2, sample2 in enumerate(synSampleList):
                syn_sample_dict.setdefault(sample2, {})
                for sample3 in synSampleList[idx2 + 1:]:
                    syn_sample_dict[sample2][sample3] = 1
            for sample2 in synSampleList:
                for sample3 in noSynSampleList:
                    syn_sample_dict[sample2][sample3] = 0

        for value2 in file_name_map.values():
            if os.path.exists(value2) and not args.debug:
                os.remove(value2)
        loci_sample1_sample2_synpd_list.append((key1, sample1_sample2_synpd))
    return loci_sample1_sample2_synpd_list


def align_column(args, genomes, work_dir, key1, value1, pool):
    """Align all sample pairs of one locus in the process pool; return (locus, {sample1: {sample2: synpd}})."""
    sample1_sample2_synpd_tmp = {}  # map<sample1, map<sample2, pd.DataFrame()> >

    # ------ Extract sequences ------
    file_name_map = {key2: os.path.join(work_dir, f"{key1}_{key2}.fa") for key2 in value1}
    results = [pool.apply_async(extract_sequences, (genomes[key2], key1, value2, file_name_map[key2])) for key2, value2 in value1.items()]
    file_name_loc_map = {key2: result.get()[1] for key2, result in zip(value1, results)}  # map<sample, map<start, end> >
    sample_list = list(value1.keys())

    # ------ minimap2 + syri ------
    results = []
    for idx1, sample1 in enumerate(sample_list):
        ref_start_tmp_list = list(file_name_loc_map[sample1].keys())
        ref_end_tmp_list = list(file_name_loc_map[sample1].values())
        ref_len_tmp_list = [abs(value3 - key3 + 1) for key3, value3 in file_name_loc_map[sample1].items()]
        if args.debug:
            logger.debug(f"Regions of {sample1} at {key1}: starts {ref_start_tmp_list}, ends {ref_end_tmp_list}, lengths {ref_len_tmp_list}")
        for sample2 in sample_list[idx1 + 1:]:
            alignment_file_name = os.path.join(work_dir, f"{key1}_{sample1}_{sample2}.sam")
            result = pool.apply_async(align_pair, (args, file_name_map[sample1], file_name_map[sample2], alignment_file_name,
                                                   ref_start_tmp_list, ref_end_tmp_list, ref_len_tmp_list))
            results.append((sample1, sample2, result))
    for sample1, sample2, result in results:
        synpd = result.get()
        if not synpd.empty:
            sample1_sample2_synpd_tmp.setdefault(sample1, {})[sample2] = synpd

    for value2 in file_name_map.values():
        if os.path.exists(value2) and not args.debug:
            os.remove(value2)
    return key1, sample1_sample2_synpd_tmp


def save_result(work_dir, sample1, sample2, synpd):
    """Append the syntenic coordinates of a sample pair to work_dir/<sample1>_<sample2>.syn.out in syri.out layout."""
    outTxt = ""
    for row in synpd.itertuples():  # ["aStart","aEnd","bStart","bEnd","aLen","bLen","iden","aDir","bDir","aChr","bChr", 'cigar']
        outTxt += '\t'.join([row.aChr, str(row.aStart), str(row.aEnd), "-", "-", row.aChr, str(row.bStart), str(row.bEnd),
                             "SYNAL", "SYN", "SYNAL", "-"]) + "\n"
    with open(os.path.join(work_dir, f"{sample1}_{sample2}.syn.out"), 'a', encoding="utf-8") as outputFile:
        outputFile.write(outTxt)


def sort_result(filePath):
    """Sort a *.syn.out file by chromosome and start."""
    with open(filePath, 'r') as f:
        lines = f.readlines()
    sorted_lines = sorted(lines, key=lambda x: (x.split()[0], int(x.split()[1])))
    with open(filePath, 'w') as f:
        f.writelines(sorted_lines)


def align_no_syn(args, genomes, no_syn_file, work_dir):
    """Align the non-syntenic regions of every sample pair in work_dir (--jobs processes); return the pair list file."""
    long_ali_loci_dict, short_ali_loci_dict = read_no_syn(no_syn_file)
    make_dir(work_dir)
    index_genomes(genomes)
    task_total = len(long_ali_loci_dict) + len(short_ali_loci_dict)
    logger.info(f"  - Regions to align: {len(short_ali_loci_dict):,} row-wise, {len(long_ali_loci_dict):,} column-wise")

    gc.freeze()  # the forked workers share the parent's objects without the garbage collector copying their pages
    with multiprocessing.get_context("fork").Pool(processes=args.jobs) as pool:  # fork: workers keep the log handler and level
        # ------ Align: row-wise chunks in parallel, then the column-wise loci one by one ------
        row_results = pool.imap_unordered(functools.partial(align_rows, args, genomes, work_dir), split_loci(short_ali_loci_dict))
        column_results = (align_column(args, genomes, work_dir, key1, value1, pool) for key1, value1 in long_ali_loci_dict.items())
        for task_count, (loci, result) in enumerate(itertools.chain(itertools.chain.from_iterable(row_results), column_results), 1):
            for sample1, value1 in result.items():
                for sample2, synpd in value1.items():
                    save_result(work_dir, sample1, sample2, synpd)
            log_progress(task_count, task_total)

        # ------ Sort ------
        synOutFilePathList = glob.glob(os.path.join(glob.escape(work_dir), "*.syn.out"))
        pool.map(sort_result, synOutFilePathList)
    gc.unfreeze()

    # ------ Pair list ------
    no_syn_alignment_file = os.path.join(work_dir, f"{args.prefix}.no_syn_alignment.out")
    with open(no_syn_alignment_file, 'w', encoding="utf-8") as f:
        for synOutFilePath in synOutFilePathList:
            fileNameList = os.path.basename(synOutFilePath).replace(".syn.out", "").split("_")
            f.write('\t'.join([fileNameList[0], fileNameList[1], synOutFilePath]) + "\n")
    return no_syn_alignment_file
