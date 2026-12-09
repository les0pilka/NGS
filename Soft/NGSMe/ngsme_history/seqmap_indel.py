"""Resolve an ELAND2 unique hit at its reported POS. No genome-wide search."""
from dataclasses import dataclass

POLICY = 'anchored-single-base-eland2-v2'


@dataclass(frozen=True)
class Edit:
    cigar: str
    md: str
    span: int
    nm: int


def _band_optimum(query, window):
    """Return (minimum edit cost, largest gap-base count among optimal paths).

    SeqMap's one-base band may allow opposite gaps at different positions.
    An equally good complex path must not silently become a SNP or a simple gap.
    """
    previous = {}
    for i in range(len(query)+1):
        row = {}
        for j in range(max(0,i-1), min(len(window),i+1)+1):
            if i==j==0:
                row[0]=(0,0)
                continue
            options=[]
            if j-1 in previous:
                cost,gaps=previous[j-1]
                options.append((cost+(query[i-1]!=window[j-1]),gaps))
            for neighbor in (previous.get(j),row.get(j-1)):
                if neighbor is not None:
                    cost,gaps=neighbor
                    options.append((cost+1,gaps-1))
            row[j]=min(options)
        previous=row
    cost,negative_gaps=min(previous.values())
    return cost,-negative_gaps


def _gap_candidates(query, window, op, distance):
    """Score all breakpoints in one pass by shifting the gap one base at a time."""
    n=len(query)
    last=n-1 if op=='I' else n
    span=n-1 if op=='I' else n+1
    if len(window)<span:
        return
    score=1+sum(a!=b for a,b in zip(query[:last],window[:last]))
    for cut in range(last,-1,-1):
        if score<=distance:
            yield (score,op,cut)
        if cut:
            score-=query[cut-1]!=window[cut-1]
            if op=='I':
                score+=query[cut]!=window[cut-1]
            else:
                score+=query[cut-1]!=window[cut]


def _describe(query, ref, op='', cut=0):
    """Build SAM CIGAR, MD and NM from the chosen path in reference orientation."""
    n=len(query)
    if op=='I':
        cigar=f'{cut}M1I{n-cut-1}M';span=n-1
    elif op=='D':
        cigar=f'{cut}M1D{n-cut}M';span=n+1
    else:
        cigar=f'{n}M';span=n
    q=r=matches=nm=0
    md=[]
    while q<n or r<span:
        if op=='I' and q==cut:
            q+=1;nm+=1
            continue
        if op=='D' and r==cut:
            md.extend((str(matches),'^'+ref[r]));matches=0;r+=1;nm+=1
            continue
        if query[q]==ref[r]:
            matches+=1
        else:
            md.extend((str(matches),ref[r]));matches=0;nm+=1
        q+=1;r+=1
    md.append(str(matches))
    return Edit(cigar,''.join(md),span,nm)


def resolve(query, window, distance):
    """Return (edit, reason). The caller supplies at most n+1 reference bases.

    Equivalent placements inside an uninterrupted exact homopolymer use the
    leftmost representation. Endpoint, gap type or non-equivalent path ties
    lack enough evidence in compact ELAND2 and are kept unmapped.
    """
    n=len(query)
    if len(window)<n-1:
        return None,'boundary_truncated'
    if distance==0 and query==window[:n]:
        return Edit(f'{n}M',str(n),n,0),'unique_best'
    if set(window)-set('ACGT'):
        return None,'ambiguous_reference_bases'
    candidates=[]
    if len(window)>=n:
        score=sum(a!=b for a,b in zip(query,window))
        if score<=distance:
            candidates.append((score,'M',0))
    for op in ('I','D'):
        candidates.extend(_gap_candidates(query,window,op,distance))
    if distance>=2:
        score,gaps=_band_optimum(query,window)
        if score==distance and gaps>=2:
            return None,'complex_edit_path'
        if score!=distance:
            return None,'native_distance_unverified'
    if not candidates or min(c[0] for c in candidates)!=distance:
        return None,'native_distance_unverified'
    best=[(op,k) for score,op,k in candidates if score==distance]
    if len({op for op,_ in best})!=1:
        return None,'ambiguous_edit_path'
    op=best[0][0]
    if op=='M':
        return _describe(query,window),'unique_best'
    cuts=sorted(k for _,k in best)
    if cuts[0]==0 or cuts[-1]==(n-1 if op=='I' else n):
        return None,'terminal_edit'
    for left,right in zip(cuts,cuts[1:]):
        bases=query if op=='I' else window
        if right!=left+1 or bases[left]!=bases[right] or query[left]!=window[left]:
            return None,'ambiguous_edit_path'
    if op == 'D':
        # Both paths end at the same reference base. Compact ELAND2 may report
        # only the earlier origin even when the adjacent ungapped path ties.
        adjacent = window[1:n + 1]
        if sum(a != b for a, b in zip(query, adjacent)) <= distance:
            return None, 'alternative_ungapped_start'
    return _describe(query,window,op,cuts[0]),'unique_best'
