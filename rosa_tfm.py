#!/usr/bin/env python3
"""Reconstructed, testable components for the Rosa TFM; no real inputs bundled."""
import argparse, csv, gzip, hashlib, json, re, statistics, sys
from pathlib import Path
from collections import Counter, defaultdict

DNA=set("ACGT")
IUPAC=set("ACGTRYSWKMBDHVN")
AA=set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
CODONS={''.join((a,b,c)): aa for (a,b,c),aa in zip(
 ((a,b,c) for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')}

def opener(p):
    return gzip.open(p,'rt') if str(p).endswith('.gz') else open(p,encoding='utf-8')

def fasta(path):
    """Read first-token FASTA IDs, reject duplicate/missing IDs and empty records."""
    name=None;chunks=[];seen=set()
    with opener(path) as fh:
        for line in fh:
            line=line.strip()
            if not line:continue
            if line.startswith('>'):
                if name is not None:
                    if not chunks:raise ValueError('empty sequence: '+name)
                    yield name,''.join(chunks).upper()
                fields=line[1:].split()
                if not fields or fields[0] in seen:raise ValueError('empty/duplicate FASTA identifier: '+line)
                name=fields[0];seen.add(name);chunks=[]
            else:
                if name is None:raise ValueError('sequence before FASTA header')
                chunks.append(line)
    if name is None:raise ValueError('empty FASTA: '+str(path))
    if not chunks:raise ValueError('empty sequence: '+name)
    yield name,''.join(chunks).upper()

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def n50(lengths):
    lengths=sorted(lengths,reverse=True);total=sum(lengths)
    if not total:return None,None
    acc=0
    for i,n in enumerate(lengths,1):
        acc+=n
        if acc*2>=total:return n,i

def qc(genome, n_run=10,min_fragment=500,output_fasta=None):
    original=[]; fragments=[];counts=Counter(); bad=set()
    writer=open(output_fasta,'w') if output_fasta else None
    try:
        for name,seq in fasta(genome):
            bad.update(set(seq)-IUPAC)
            original.append(len(seq));counts.update(seq)
            for i,part in enumerate(re.split('N{'+str(n_run)+',}',seq),1):
                if len(part)<min_fragment:continue
                fragments.append(len(part))
                if writer:writer.write(f'>{name}__fragment_{i}\n{part}\n')
    finally:
        if writer:writer.close()
    if bad:raise ValueError(f'non-IUPAC DNA: {sorted(bad)}')
    total=sum(original);resolved=sum(counts[x] for x in DNA)
    o,l=n50(original);c,k=n50(fragments)
    return dict(sha256=sha256(genome),records=len(original),total_bp=total,max_bp=max(original),
        gc_pct=(100*(counts['G']+counts['C'])/resolved if resolved else None),
        n_pct=100*counts['N']/total,n_per_100kb=100000*counts['N']/total,
        n50_original=o,l50_original=l,fragments=len(fragments),fragment_bp=sum(fragments),
        n50_fragment=c,l50_fragment=k,reduction_pct=100*(o-c)/o if c else None,
        min_fragment=min_fragment,n_run=n_run)

def annotation_qc(genome,gff,cds,proteins):
    lengths={k:len(s) for k,s in fasta(genome)}
    counts=Counter();issues=Counter()
    with opener(gff) as f:
        for line in f:
            if line.startswith('##FASTA'):break
            if line.startswith('#') or not line.strip():continue
            cols=line.rstrip('\r\n').split('\t')
            if len(cols)!=9:issues['invalid_columns']+=1;continue
            chrom,_,kind,lo,hi,_,strand,phase,_=cols
            counts[kind]+=1
            try:lo,hi=int(lo),int(hi)
            except ValueError:issues['invalid_coordinates']+=1;continue
            if chrom not in lengths:issues['unknown_seqid']+=1
            elif not 1<=lo<=hi<=lengths[chrom]:issues['out_of_bounds']+=1
            if kind=='CDS' and phase not in {'0','1','2'}:issues['invalid_CDS_phase']+=1
    coding=dict(fasta(cds));prot=dict(fasta(proteins))
    return dict(features=dict(counts),gff_issues=dict(issues),cds_count=len(coding),protein_count=len(prot),
                cds_only=sorted(coding.keys()-prot.keys()),protein_only=sorted(prot.keys()-coding.keys()),
                cds_non_multiple_3=sum(len(s)%3!=0 for s in coding.values()),
                cds_with_N=sum('N' in s for s in coding.values()),cds_invalid_alphabet=sum(bool(set(s)-IUPAC) for s in coding.values()),
                protein_internal_stop=sum('*' in s[:-1] for s in prot.values()),protein_X=sum('X' in s for s in prot.values()),
                protein_invalid_alphabet=sum(bool(set(s)-AA) for s in prot.values()))

def busco_intersection(paths,out):
    """paths: taxon=BUSCO single_copy_busco_sequences dir, retain one .fna per group."""
    panel={}
    for item in paths:
        tax,folder=item.split('=',1)
        if tax in panel or not re.fullmatch(r'[A-Za-z0-9_.-]+',tax):raise ValueError('invalid/duplicate taxon ID')
        mapping={}
        for p in sorted(Path(folder).glob('*.fna')):
            seqs=list(fasta(p))
            if len(seqs)!=1:raise ValueError(f'not single-copy: {p}')
            seq=seqs[0][1]
            if set(seq)-IUPAC:raise ValueError(f'invalid DNA in {p}')
            if sum(x not in DNA for x in seq)/len(seq)<=0.01:mapping[p.stem]=seq
        if not mapping:raise ValueError(f'no usable BUSCO nucleotide files for {tax}')
        panel[tax]=mapping
    common=set.intersection(*(set(m) for m in panel.values()))
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if list(out.glob('*.fa')):raise ValueError('output contains old locus files; choose empty directory')
    for locus in sorted(common):
        (out/(locus+'.fa')).write_text(''.join(f'>{tax}\n{panel[tax][locus]}\n' for tax in panel))
    return dict(taxa=list(panel),per_taxon={t:len(m) for t,m in panel.items()},shared=len(common))

def concatenate(inputs,taxa,out,occupancy=.9,min_cols=300,max_gap=.2,min_loci=100):
    """Input: already MAFFT-aligned nucleotide FASTAs, same taxon IDs in every locus.
    Length ratio uses ungapped lengths before trimming; occupancy is terminal-specific
    A/C/G/T fraction after <=20% gap-column filter. Ambiguity counts as unavailable."""
    if len(set(taxa))!=len(taxa):raise ValueError('duplicate taxa')
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise ValueError('output directory not empty; choose a new directory')
    matrix={t:[] for t in taxa}; rows=[]; parts=[];pos=1
    for path in sorted(Path(inputs).glob('*.fa')):
        seqs=dict(fasta(path)); reason='';before=0;after=0; variable=0;informative=0;minocc=None
        if set(seqs)!=set(taxa):reason='taxon_set'
        elif len(set(map(len,seqs.values())))!=1:reason='unequal_alignment'
        else:
            before=len(next(iter(seqs.values())))
            if any(set(s)-(IUPAC|{'-'}) for s in seqs.values()):reason='invalid_alphabet'
            else:
                lengths=[len(s.replace('-','')) for s in seqs.values()]; med=statistics.median(lengths)
                if not med or not all(.7*med<=n<=1.3*med for n in lengths):reason='length_ratio'
                else:
                    columns=[i for i in range(before) if sum(seqs[t][i]=='-' for t in taxa)/len(taxa)<=max_gap]
                    after=len(columns)
                    if after<min_cols:reason='length_after_trim'
                    else:
                        trimmed={t:''.join(seqs[t][i] for i in columns) for t in taxa}
                        minocc=min(sum(b in DNA for b in s)/after for s in trimmed.values())
                        if minocc<occupancy:reason='occupancy'
                        else:
                            for col in zip(*(trimmed[t] for t in taxa)):
                                freq=Counter(b for b in col if b in DNA)
                                variable+=len(freq)>=2;informative+=sum(n>=2 for n in freq.values())>=2
                            parts.append(f'DNA, {path.stem} = {pos}-{pos+after-1}')
                            pos+=after
                            for t in taxa:matrix[t].append(trimmed[t])
                            kept=out/'loci';kept.mkdir(exist_ok=True)
                            (kept/path.name).write_text(''.join(f'>{t}\n{trimmed[t]}\n' for t in taxa))
        rows.append(dict(locus=path.stem,before=before,after=after,min_occupancy=minocc,
                         variable=variable,informative=informative,status=reason or 'retained'))
    write_tsv(out/'filter_log.tsv',rows,['locus','before','after','min_occupancy','variable','informative','status'])
    if len(parts)<min_loci:raise ValueError(f'only {len(parts)} retained loci, minimum {min_loci}')
    (out/'matrix.fa').write_text(''.join(f'>{t}\n{"".join(matrix[t])}\n' for t in taxa))
    (out/'partitions.txt').write_text('\n'.join(parts)+'\n')
    return dict(loci=len(parts),sites=pos-1,occupancy=occupancy)

def compare_alignment(path,reference,target,codon=False):
    """Aligned *homologous* pair only. Caller validates orthology, orientation, phase
    and masks multi-mapping columns before calling. CDS uses whole codons.
    Positions returned are 1-based alignment and ungapped reference sequence positions,
    NOT genomic coordinates. Multi-base codon differences are reported jointly."""
    seqs=dict(fasta(path));a,b=seqs[reference],seqs[target]
    if len(a)!=len(b):raise ValueError('unequal alignment')
    step=3 if codon else 1
    if len(a)%step:raise ValueError('alignment length not multiple of three')
    if codon and any('-' in chunk and chunk!='---' for s in (a,b) for chunk in (s[i:i+3] for i in range(0,len(s),3))):
        raise ValueError('partial codon gap; verify phase/codon projection')
    rows=[];eligible=0;differences=0;missing=0;gap_units=0;rp=0
    for i in range(0,len(a),step):
        x,y=a[i:i+step],b[i:i+step];ref_start=rp+1;rp+=sum(base!='-' for base in x)
        if '-' in x or '-' in y:
            gap_units+=1;continue
        if set(x+y)-DNA:missing+=1;continue
        eligible+=step
        n=sum(c!=d for c,d in zip(x,y))
        if not n:continue
        differences+=n
        effect='noncoding';aa0=aa1=''
        if codon:
            aa0,aa1=CODONS[x],CODONS[y]
            effect=('synonymous' if aa0==aa1 else 'stop_gain' if aa1=='*' else 'stop_loss' if aa0=='*' else 'amino_acid_change')
        rows.append(dict(alignment_pos_1based=i+1,ref_sequence_pos_1based=ref_start,
                         ref=x,target=y,base_differences=n,ref_aa=aa0,target_aa=aa1,effect=effect))
    summary=dict(reference=reference,target=target,unit='codon' if codon else 'base',
                 evaluable_positions=eligible,base_differences=differences,affected_units=len(rows),
                 gap_units=gap_units,ambiguous_units=missing,density_per_1000=1000*differences/eligible if eligible else None,
                 effect_counts=dict(Counter(x['effect'] for x in rows)))
    return summary,rows

def blast_candidates(path,identity=60,coverage=70,evalue=1e-5):
    """Conservative single-HSP screen; no summing overlapping HSPs. Retains tied top hits.
    Expected outfmt: qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen."""
    hits=defaultdict(list)
    with opener(path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            q,s,idn,L,qs,qe,ss,se,e,bit,ql,sl=line.rstrip().split('\t')
            idn,e,bit=float(idn),float(e),float(bit)
            qc=100*(abs(int(qe)-int(qs))+1)/int(ql);sc=100*(abs(int(se)-int(ss))+1)/int(sl)
            if idn>=identity and qc>=coverage and sc>=coverage and e<=evalue:
                hits[q].append(dict(query=q,subject=s,identity=idn,qcov=qc,scov=sc,evalue=e,bitscore=bit))
    tops={}
    for q,rows in hits.items():
        top=max(r['bitscore'] for r in rows)
        # Deduplicate subjects; a tied distinct subject is explicitly ambiguous.
        tops[q]={r['subject']:r for r in rows if r['bitscore']==top}
    return tops

def reciprocal(forward,reverse,identity=60,coverage=70,evalue=1e-5):
    f=blast_candidates(forward,identity,coverage,evalue);r=blast_candidates(reverse,identity,coverage,evalue)
    rows=[]
    for q,subjects in sorted(f.items()):
        for s,row in sorted(subjects.items()):
            rev=r.get(s,{})
            status='unique_RBH' if len(subjects)==len(rev)==1 and q in rev else 'ambiguous_tie' if q in rev else 'not_reciprocal'
            rows.append({**row,'status':status})
    return rows

def write_tsv(path,rows,fields):
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)

def emit(value,path=None):
    s=json.dumps(value,ensure_ascii=False,indent=2)+'\n'
    if path:Path(path).write_text(s)
    else:print(s,end='')

def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='cmd',required=True)
    x=sub.add_parser('qc');x.add_argument('genome');x.add_argument('--n-run',type=int,default=10);x.add_argument('--min-fragment',type=int,default=500);x.add_argument('--fragment-fasta');x.add_argument('--json')
    x=sub.add_parser('annotation');[x.add_argument(y) for y in ['genome','gff','cds','proteins']];x.add_argument('--json')
    x=sub.add_parser('busco-intersection');x.add_argument('inputs',nargs='+');x.add_argument('--out',required=True)
    x=sub.add_parser('concat');x.add_argument('inputs');x.add_argument('--taxa',nargs='+',required=True);x.add_argument('--out',required=True);x.add_argument('--occupancy',type=float,default=.9);x.add_argument('--min-cols',type=int,default=300);x.add_argument('--max-gap',type=float,default=.2);x.add_argument('--min-loci',type=int,default=100)
    x=sub.add_parser('compare');x.add_argument('alignment');x.add_argument('--reference',required=True);x.add_argument('--target',required=True);x.add_argument('--codon',action='store_true');x.add_argument('--out',required=True)
    x=sub.add_parser('rbh');x.add_argument('forward');x.add_argument('reverse');x.add_argument('--identity',type=float,default=60);x.add_argument('--coverage',type=float,default=70);x.add_argument('--evalue',type=float,default=1e-5);x.add_argument('--out',required=True)
    x=sub.add_parser('sha256');x.add_argument('files',nargs='+')
    a=p.parse_args()
    if a.cmd=='qc':
        if a.n_run<1 or a.min_fragment<1:p.error('positive thresholds required')
        emit(qc(a.genome,a.n_run,a.min_fragment,a.fragment_fasta),a.json)
    elif a.cmd=='annotation':emit(annotation_qc(a.genome,a.gff,a.cds,a.proteins),a.json)
    elif a.cmd=='busco-intersection':emit(busco_intersection(a.inputs,a.out))
    elif a.cmd=='concat':emit(concatenate(a.inputs,a.taxa,a.out,a.occupancy,a.min_cols,a.max_gap,a.min_loci))
    elif a.cmd=='compare':
        summary,rows=compare_alignment(a.alignment,a.reference,a.target,a.codon);out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
        emit(summary,out/'summary.json');write_tsv(out/'differences.tsv',rows,['alignment_pos_1based','ref_sequence_pos_1based','ref','target','base_differences','ref_aa','target_aa','effect'])
    elif a.cmd=='rbh':
        rows=reciprocal(a.forward,a.reverse,a.identity,a.coverage,a.evalue);write_tsv(a.out,rows,['query','subject','identity','qcov','scov','evalue','bitscore','status'])
    elif a.cmd=='sha256':emit({x:sha256(x) for x in a.files})
if __name__=='__main__':main()
