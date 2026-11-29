#!/usr/bin/env python3

# resscan/homscan_process_sam.py
import argparse
import os
import sys
import re
import csv
import math
from collections import defaultdict
try:
    from resscan.utils import BColors
except ImportError:
    from utils import BColors

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'TCT': 'S', 'TCC': 'S',
    'TCA': 'S', 'TCG': 'S', 'TAT': 'Y', 'TAC': 'Y', 'TAA': '_', 'TAG': '_',
    'TGT': 'C', 'TGC': 'C', 'TGA': '_', 'TGG': 'W', 'CTT': 'L', 'CTC': 'L',
    'CTA': 'L', 'CTG': 'L', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q', 'CGT': 'R', 'CGC': 'R',
    'CGA': 'R', 'CGG': 'R', 'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T', 'AAT': 'N', 'AAC': 'N',
    'AAA': 'K', 'AAG': 'K', 'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V', 'GCT': 'A', 'GCC': 'A',
    'GCA': 'A', 'GCG': 'A', 'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

def translate_codon(codon):
    """Translates a single codon. Handles gaps and ambiguous bases."""
    if len(codon) != 3 or '-' in codon or 'N' in codon.upper():
        return 'X'
    return CODON_TABLE.get(codon.upper(), 'X')

_COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def reverse_complement(seq):
    return seq.translate(_COMPLEMENT)[::-1]

def calculate_protein_metrics(cigar, pos, query_seq, ref_nuc_seq):
    """
    Calculates protein PID, mismatches, and the denominator (codons compared).
    Returns a tuple: (pid, mismatches, denominator).
    """
    aligned_ref_nuc, aligned_query_nuc = [], []
    query_cursor, ref_pos = 0, pos - 1

    cigar_parts = re.findall(r'(\d+)([MDN=XISH])', cigar)
    for length, op in cigar_parts:
        length = int(length)
        if op in ('M', '=', 'X'):
            aligned_ref_nuc.append(ref_nuc_seq[ref_pos : ref_pos + length])
            aligned_query_nuc.append(query_seq[query_cursor : query_cursor + length])
            ref_pos += length
            query_cursor += length
        elif op == 'I':
            aligned_ref_nuc.append('-' * length)
            aligned_query_nuc.append(query_seq[query_cursor : query_cursor + length])
            query_cursor += length
        elif op == 'D':
            aligned_ref_nuc.append(ref_nuc_seq[ref_pos : ref_pos + length])
            aligned_query_nuc.append('-' * length)
            ref_pos += length
        elif op in ('S', 'H'):
            query_cursor += length

    frame_offset = (pos - 1) % 3
    padded_ref_str = ('-' * frame_offset) + "".join(aligned_ref_nuc)
    padded_query_str = ('-' * frame_offset) + "".join(aligned_query_nuc)

    if len(padded_ref_str) % 3 != 0:
        padding_needed = 3 - (len(padded_ref_str) % 3)
        padded_ref_str += '-' * padding_needed
        padded_query_str += '-' * padding_needed

    matches, codons_compared = 0, 0
    for i in range(0, len(padded_ref_str), 3):
        ref_codon = padded_ref_str[i:i+3]
        
        if len(ref_codon) == 3 and '-' not in ref_codon:
            ref_aa = translate_codon(ref_codon)
            
            if ref_aa not in ('_', 'X'):
                codons_compared += 1
                query_codon = padded_query_str[i:i+3]
                query_aa = translate_codon(query_codon)
                if ref_aa == query_aa:
                    matches += 1
    
    if codons_compared == 0:
        return (0.0, 0, 0)
    
    pid = (matches / codons_compared) * 100.0
    mismatches = codons_compared - matches
    return (pid, mismatches, codons_compared)

def parse_fasta_db(db_path):
    """Parses a FASTA file to get sequence lengths and nucleotide sequences."""
    print(BColors.cyan(f"--- Parsing reference database from: {db_path} ---"))
    if not os.path.exists(db_path):
        print(BColors.red(f"Error: Database file not found at '{db_path}'"), file=sys.stderr)
        sys.exit(1)
        
    lengths, sequences = {}, {}
    current_id, current_seq_parts = None, []

    with open(db_path, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_id:
                    nuc_seq = "".join(current_seq_parts)
                    sequences[current_id] = nuc_seq
                    lengths[current_id] = len(nuc_seq)
                current_id = line[1:] 
                current_seq_parts = []
            else:
                current_seq_parts.append(line.upper())
    
    if current_id:
        nuc_seq = "".join(current_seq_parts)
        sequences[current_id] = nuc_seq
        lengths[current_id] = len(nuc_seq)
        
    print(BColors.green(f"--- Found and processed {len(sequences)} sequences in the database."))
    return lengths, sequences

def get_nm_tag(optional_fields):
    for field in optional_fields:
        if field.startswith('NM:i:'):
            try: return int(field[5:])
            except (ValueError, IndexError): return None
    return None
    
def get_alignment_length_from_cigar(cigar):
    parts = re.findall(r'(\d+)([MDN=X])', cigar)
    return sum(int(num) for num, op in parts)

def get_read_length_from_cigar(cigar):
    """
    Full length of the original read, reconstructed from the CIGAR.
    Sums the operations that consume query bases (M/I/S/=/X) plus hard-clipped
    bases (H), which are absent from SEQ on supplementary alignments.
    """
    parts = re.findall(r'(\d+)([MIS=XH])', cigar)
    return sum(int(num) for num, op in parts)

def terminal_insertions_as_clips(cigar):
    """
    Rewrites an insertion at either end of an alignment as a soft clip.

    When BWA is made to align reads end to end, read bases it cannot place at
    an end of the alignment are reported as an insertion (19I131M) where they
    would otherwise be clipped (19S131M). No reference base lies on the outer
    side of such an insertion, so it says the same as a clip: that end of the
    read is not aligned. Treating it as a clip applies the usual rule (allowed
    only where the reference ends) and keeps the unaligned bases out of the
    identity and out of the reading frame.

    Returns the rewritten CIGAR and the number of bases moved from insertion
    to clip, which the caller subtracts from the edit distance (NM).
    """
    ops = [[int(n), op] for n, op in re.findall(r'(\d+)([MIDN=XSHP])', cigar)]
    moved = 0
    for end in (0, -1):
        step = 1 if end == 0 else -1
        i = end
        while -len(ops) <= i < len(ops) and ops[i][1] in ('S', 'H'):
            i += step
        if -len(ops) <= i < len(ops) and ops[i][1] == 'I':
            moved += ops[i][0]
            ops[i][1] = 'S'
    if not moved:
        return cigar, 0
    merged = []
    for n, op in ops:
        if merged and op == 'S' and merged[-1][1] == 'S':
            merged[-1][0] += n
        else:
            merged.append([n, op])
    return "".join(f"{n}{op}" for n, op in merged), moved

def read_differences(cigar, pos, query_seq, ref_nuc_seq, is_reverse):
    """Where a read differs from a reference, in the read's own coordinates.

    Returns (start, end, differences): the stretch of the read that is aligned
    to the reference, and the read positions at which it differs from it
    (mismatch, inserted base, or the position following a deletion). Positions
    are counted along the read as sequenced, so that alignments of the same read
    on either strand can be compared.
    """
    diffs, cursor, ref_pos, start, end = [], 0, pos - 1, None, 0
    for length, op in re.findall(r'(\d+)([MDN=XISH])', cigar):
        length = int(length)
        if op in ('M', '=', 'X'):
            if start is None:
                start = cursor
            for i in range(length):
                if ref_pos + i >= len(ref_nuc_seq) or cursor + i >= len(query_seq) or query_seq[cursor + i].upper() != ref_nuc_seq[ref_pos + i]:
                    diffs.append(cursor + i)
            cursor += length; ref_pos += length; end = cursor
        elif op == 'I':
            if start is None:
                start = cursor
            diffs.extend(range(cursor, cursor + length))
            cursor += length; end = cursor
        elif op in ('D', 'N'):
            diffs.append(cursor)
            ref_pos += length
        elif op in ('S', 'H'):
            cursor += length
    start = start or 0
    if is_reverse:
        n = len(query_seq)
        return n - end, n - start, [n - 1 - d for d in diffs]
    return start, end, diffs

def keep_best_matches(hits):
    """Keeps, for each read, only the references it matches best.

    A read that passes the identity threshold for several references does not
    necessarily match them equally well: it may be identical to one allele and
    differ from another at one base. Such a read carries evidence for the first
    allele and is not ambiguous between the two.

    The references are compared over the same bases of the read: the stretch
    that is aligned to every one of them. Where alleles differ in length, a read
    near a gene end reaches further along the longer reference, and comparing
    whole alignments would favour the longer one for bases the shorter one does
    not have. Within the shared stretch the differences (mismatches, inserted and
    deleted bases) are counted, and the references with the fewest are kept,
    exact ties included. Returns the reduced list of hits and the number of
    references left per read.
    """
    by_read = defaultdict(list)
    for hit in hits:
        by_read[hit["query_id"]].append(hit)
    kept = []
    for read_hits in by_read.values():
        if len(read_hits) == 1:
            kept.extend(read_hits)
            continue
        lo = max(h["_span"][0] for h in read_hits)
        hi = min(h["_span"][1] for h in read_hits)
        scores = [sum(lo <= d < hi for d in h["_diffs"]) for h in read_hits]
        best = min(scores)
        kept.extend(h for h, s in zip(read_hits, scores) if s == best)
    per_read = defaultdict(int)
    for hit in kept:
        per_read[hit["query_id"]] += 1
    return kept, per_read

def required_alignment_length(read_length, min_aln_len, min_aln_frac):
    """
    Minimum aligned length a read must present to be assigned to a gene.

    Two rules combine, and the stricter applies: a fraction of the read's own
    length, and an absolute floor. At a fraction of 0.5 the window over which a
    read gathers evidence for a gene equals the gene length exactly, so
    per-kilobase abundance is unbiased regardless of read length. The floor
    guards specificity for very short reads; it binds only below
    min_aln_len / min_aln_frac.
    """
    frac_requirement = 0
    if min_aln_frac > 0 and read_length > 0:
        frac_requirement = math.ceil(read_length * min_aln_frac)
    return max(int(min_aln_len), frac_requirement)

def is_valid_alignment(cigar, pos, aln_len, target_len):
    """
    Checks if an alignment is valid under the strict full-read alignment policy.
    Clipping is only allowed if the alignment reaches the end of the reference.
    """
    has_clipping = 'S' in cigar or 'H' in cigar
    if not has_clipping:
        return True

    cigar_ops = re.findall(r'(\d+)([A-Z])', cigar)
    
    if cigar_ops[0][1] in ('S', 'H') and len(cigar_ops) == 2:
        if pos == 1:
            return True

    if cigar_ops[-1][1] in ('S', 'H') and len(cigar_ops) == 2:
        if (pos + aln_len - 1) == target_len:
            return True
            
    if cigar_ops[0][1] in ('S', 'H') and cigar_ops[-1][1] in ('S', 'H'):
        if pos == 1 and (pos + aln_len - 1) == target_len:
            return True

    return False

def process_sam_file(sam_path, db_lengths, db_sequences, tmp_dir, min_aln_len, min_aln_frac, file_idx, debug_writer, allowed_gene_types, pid_cutoff, pid_type, ambiguity='threshold'):
    pid_cutoff_percent = pid_cutoff * 100.0
    pid_column_name = f"{pid_type}_pid"
    print(BColors.cyan(f"\n--- Processing SAM file: {os.path.basename(sam_path)} (Input File #{file_idx}) ---"))
    print(BColors.cyan(f"--- Applying filter: {pid_column_name} >= {pid_cutoff_percent:.2f}% ---"))
    print(BColors.cyan(f"--- Applying filter: aligned length >= max({min_aln_len}, {min_aln_frac:g} x read length) ---"))
    
    query_sequences = {}
    with open(sam_path, 'r') as f:
        for line in f:
            if line.startswith('@'): continue
            try:
                fields = line.strip().split('\t')
                original_qname = fields[0]
                suffixed_qname = f"{original_qname}_{file_idx}"
                seq = fields[9]
                if seq == '*': continue
                flag = int(fields[1])
                # Only the primary record carries the complete read: secondary
                # records hold '*', and supplementary records are hard-clipped
                # and written after the primary, so letting them in would
                # replace the full read with a fragment of it. The strand is
                # kept because SEQ is stored on the forward reference strand.
                if not (flag & 0x900):
                    query_sequences[suffixed_qname] = (seq, bool(flag & 0x10))
                elif suffixed_qname not in query_sequences and 'H' not in fields[5]:
                    query_sequences[suffixed_qname] = (seq, bool(flag & 0x10))
            except (IndexError, ValueError): continue

    input_basename = os.path.basename(sam_path)
    hits_path = os.path.join(tmp_dir, f"{input_basename}_hits.tsv")
    
    passing_hits = []
    hits_by_query_id = defaultdict(int)

    with open(sam_path, 'r') as f_in:
        for line in f_in:
            if line.startswith('@'): continue
            
            try:
                fields = line.strip().split('\t')
                original_qname = fields[0]
                suffixed_qname = f"{original_qname}_{file_idx}"
                
                cached = query_sequences.get(suffixed_qname)
                if not cached: continue
                # An alignment on the opposite strand to the cached record needs
                # the read reverse-complemented before codons can be compared.
                actual_seq, cached_is_reverse = cached
                if bool(int(fields[1]) & 0x10) != cached_is_reverse:
                    actual_seq = reverse_complement(actual_seq)

                rname = fields[2]
                if rname == '*': continue

                gene_type_match = re.search(r'__([HKVORU])(?:__|$)', rname)
                if not gene_type_match:
                    print(BColors.yellow(f"Warning: Skipping SAM line due to unparseable gene type in RNAME: {rname}"), file=sys.stderr)
                    continue
                gene_type = gene_type_match.group(1)

                debug_row = None
                if debug_writer:
                    debug_row = {
                        'query_id': suffixed_qname, 'ARO_matched': rname,
                        'status': 'N/A', 'reason': 'N/A', 'details': 'N/A',
                        'nucleotide_pid': 'N/A', 'aln_len': 'N/A'
                    }

                if gene_type not in allowed_gene_types:
                    if debug_writer:
                        debug_row['status'] = 'Skipped'
                        debug_row['reason'] = 'Gene type not in specified list'
                        debug_row['details'] = f"Gene type was '{gene_type}', allowed types are {list(allowed_gene_types)}"
                        debug_writer.writerow(debug_row)
                    continue

                pos_str = fields[3]
                cigar, unaligned_end_bases = terminal_insertions_as_clips(fields[5])
                optional_fields = fields[11:]

                aln_len = get_alignment_length_from_cigar(cigar)
                if debug_writer:
                    debug_row['aln_len'] = aln_len

                # SEQ carries the full read except on hard-clipped records, which
                # are the only case needing the (more costly) CIGAR reconstruction.
                read_length = len(actual_seq)
                if 'H' in cigar:
                    read_length = max(read_length, get_read_length_from_cigar(cigar))
                required_aln_len = required_alignment_length(read_length, min_aln_len, min_aln_frac)

                if aln_len < required_aln_len:
                    if debug_writer:
                        debug_row['status'] = 'Rejected'
                        debug_row['reason'] = 'Alignment length below cutoff'
                        debug_row['details'] = (f"Aln length {aln_len} < {required_aln_len} "
                                                f"(read length {read_length}, floor {min_aln_len}, "
                                                f"fraction {min_aln_frac:g})")
                        debug_writer.writerow(debug_row)
                    continue

                pos = int(pos_str)
                target_length = db_lengths.get(rname)
                
                if not is_valid_alignment(cigar, pos, aln_len, target_length):
                    if debug_writer:
                        debug_row['status'] = 'Rejected'
                        debug_row['reason'] = 'Does not meet full read alignment criteria'
                        debug_row['details'] = f"CIGAR: {cigar}, POS: {pos}, REF_LEN: {target_length}"
                        debug_writer.writerow(debug_row)
                    continue

                num_mismatches = get_nm_tag(optional_fields)
                if num_mismatches is not None:
                    num_mismatches -= unaligned_end_bases
                nuc_pid = 0.0
                if num_mismatches is not None and aln_len > 0:
                    nuc_pid = ((aln_len - num_mismatches) / aln_len) * 100
                
                prot_pid, prot_mismatches, prot_denom = 0.0, 0, 0
                ref_nuc_seq = db_sequences.get(rname)
                if ref_nuc_seq:
                    prot_pid, prot_mismatches, prot_denom = calculate_protein_metrics(cigar, pos, actual_seq, ref_nuc_seq)
                
                current_pid_to_check = prot_pid if pid_type == 'protein' else nuc_pid
                if current_pid_to_check < pid_cutoff_percent:
                    if debug_writer:
                        debug_row['status'] = 'Rejected'
                        debug_row['reason'] = f'PID below cutoff'
                        debug_row['details'] = f'{pid_column_name} {current_pid_to_check:.2f}% < {pid_cutoff_percent:.2f}%'
                        debug_row['nucleotide_pid'] = f"{nuc_pid:.2f}"
                        debug_writer.writerow(debug_row)
                    continue

                if debug_writer:
                    debug_row['status'] = 'Accepted'
                    debug_row['reason'] = 'Passes all filters'
                    debug_row['nucleotide_pid'] = f"{nuc_pid:.2f}"
                    debug_writer.writerow(debug_row)

                final_prot_pid = prot_pid
                if prot_pid < nuc_pid:
                    final_prot_pid = nuc_pid

                hit_data = {
                    "ARO_matched": rname, "query_id": suffixed_qname,
                    "nucleotide_pid": f"{nuc_pid:.2f}",
                    "nucleotide_mismatches": str(num_mismatches) if num_mismatches is not None else "NA",
                    "nucleotide_denominator": str(aln_len),
                    "protein_pid": f"{final_prot_pid:.2f}",
                    "protein_mismatches": str(prot_mismatches),
                    "protein_denominator": str(prot_denom),
                    "position_on_ref": pos_str,
                    "read_length": str(read_length),
                    "target_length": str(target_length or "NA")
                }
                if ambiguity == 'best-match':
                    start, end, diffs = read_differences(cigar, pos, actual_seq, ref_nuc_seq or "", bool(int(fields[1]) & 0x10))
                    hit_data["_span"], hit_data["_diffs"] = (start, end), diffs

                passing_hits.append(hit_data)
                hits_by_query_id[suffixed_qname] += 1

            except (IndexError, ValueError) as e:
                print(BColors.yellow(f"Warning: Skipping malformed SAM line: {line.strip()} | Error: {e}"), file=sys.stderr)
                continue
    
    if ambiguity == 'best-match':
        passing_hits, hits_by_query_id = keep_best_matches(passing_hits)
        print(BColors.cyan("--- Ambiguity: a read is kept only with the references it matches best (exact ties) ---"))

    print(BColors.cyan(f"--- Found {len(passing_hits)} hits passing all filters. Writing to output... ---"))

    try:
        with open(hits_path, 'w', newline='') as f_hits:
            header = [
                "ARO_matched", "query_id",
                "nucleotide_pid", "nucleotide_mismatches", "nucleotide_denominator",
                "protein_pid", "protein_mismatches", "protein_denominator",
                "position_on_ref", "read_length", "target_length", "uniqueness"
            ]
            writer = csv.DictWriter(f_hits, fieldnames=header, delimiter='\t', extrasaction='ignore')
            writer.writeheader()

            for hit in passing_hits:
                query_id = hit['query_id']
                uniqueness = "UNIQUE" if hits_by_query_id[query_id] == 1 else "NOT_UNIQUE"
                hit['uniqueness'] = uniqueness
                writer.writerow(hit)

    except Exception as e:
        print(BColors.red(f"Error writing hits file {hits_path}: {e}"), file=sys.stderr)
        sys.exit(1)
    
    files_created = [hits_path]
    print(BColors.green("--- Analysis complete. Generated files: ---"))
    for f in files_created: print(f"- {f}")
    return files_created

def main():
    parser = argparse.ArgumentParser(description="Analyzes SAM files for AMR hits against an AMR database.")
    parser.add_argument("-i", "--input-files", required=True, help="Comma-delimited list of input SAM files.")
    parser.add_argument("-d", "--db", required=True, help="Path to the reference database FASTA file.")
    parser.add_argument("--tmp-dir", default=".", help="Directory for output files.")
    parser.add_argument(
        "--output-prefix",
        required=True,
        help="Prefix for the output debug file (e.g., 'MyProject')."
    )
    parser.add_argument(
        "--min-aln-len",
        type=int,
        default=40,
        help="Absolute floor (in base pairs) on the aligned length of a hit. Applied together "
             "with --min-aln-frac; the stricter of the two governs. Reads shorter than this "
             "value can never be assigned. Default: 40"
    )
    parser.add_argument(
        "--min-aln-frac",
        type=float,
        default=0.5,
        help="Minimum fraction of a read's own length that must align for the hit to be "
             "reported. At 0.5 the per-kilobase abundance is unbiased at any read length. "
             "Set to 0 to use --min-aln-len alone. Default: 0.5"
    )
    parser.add_argument(
        "--gene-types",
        default='H',
        help="Comma-delimited list of gene types to process (e.g., 'H,K'). Default: 'H'"
    )
    parser.add_argument(
        "--pid-cutoff",
        type=float,
        default=0.9,
        help="Minimum percent identity to consider a hit (0.0-1.0 scale). Default: 0.9"
    )
    parser.add_argument(
        "--pid-type",
        choices=['protein', 'nucleotide'],
        default='protein',
        help="PID type to use for filtering. Default: protein"
    )
    parser.add_argument(
        "--ambiguity",
        choices=['threshold', 'best-match'],
        default='threshold',
        help="Which references a read is reported with when it passes the identity threshold "
             "for several. 'threshold': all of them. 'best-match': only those with the fewest "
             "differences over the part of the read aligned to all of them (ties kept). "
             "Default: threshold"
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Enable debug mode, which creates a detailed log file of all homology checks."
    )
    args = parser.parse_args()

    os.makedirs(args.tmp_dir, exist_ok=True)
    input_files_list = [f.strip() for f in args.input_files.split(',') if f.strip()]
    if not input_files_list:
        print(BColors.red("Error: No input SAM files provided."), file=sys.stderr)
        sys.exit(1)

    db_lengths, db_sequences = parse_fasta_db(args.db)

    allowed_gene_types = {t.strip().upper() for t in args.gene_types.split(',') if t.strip()}
    print(BColors.cyan(f"--- Processing gene types: {', '.join(sorted(list(allowed_gene_types)))} ---"))

    debug_writer = None
    debug_file = None
    if args.debug:
        debug_output_path = os.path.join(args.tmp_dir, f"{args.output_prefix}_homology_debug.tsv")
        print(BColors.yellow(f"--- DEBUG MODE ON. Writing detailed log to: {debug_output_path} ---"))
        debug_file = open(debug_output_path, 'w', newline='')
        header = ['query_id', 'ARO_matched', 'status', 'reason', 'details', 'nucleotide_pid', 'aln_len']
        debug_writer = csv.DictWriter(debug_file, fieldnames=header, delimiter='\t')
        debug_writer.writeheader()

    all_created_files = []
    for i, sam_file in enumerate(input_files_list):
        if not os.path.exists(sam_file):
            print(BColors.yellow(f"Warning: Input file not found, skipping: {sam_file}"), file=sys.stderr)
            continue
        created = process_sam_file(
            sam_file, db_lengths, db_sequences, args.tmp_dir, args.min_aln_len, args.min_aln_frac,
            i + 1, debug_writer, allowed_gene_types, args.pid_cutoff, args.pid_type, args.ambiguity
        )
        all_created_files.extend(created)

    if debug_file:
        debug_file.close()

    print(BColors.green("\n\n--- All Processing Complete ---"))
    print("The following output files were generated in total:")
    for f in all_created_files: print(f"- {f}")

if __name__ == "__main__":
    main()
    