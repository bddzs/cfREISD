"""Boundaries on the written reference strand, without sequencing reads."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operator/engine'))
from modules.digestion_simulator import contextual_cuts,simulate_digest
from modules.fragment_filter import filter_fragments
from modules.double_enzyme_engine import build_pair_fragments
class Ref:
    def fetch(self,chrom,start,end):return 'AACCGGAAAACCGGAACCCC'[start:end]
ref=Ref()
enzyme={'enzyme_name':'MspI','recognition_sequence':'C^CGG'}
for start,end,expected in [(3,11,{3,11}),(4,11,{11}),(4,10,set()),(2,14,{3,11})]:
    parent=dict(chrom='chr1',start=start,end=end)
    cuts=contextual_cuts(parent,'C^CGG',ref)
    assert cuts==expected
    single=simulate_digest(parent,enzyme,ref)
    double=build_pair_fragments(parent,[c-start for c in cuts],'pair')
    assert [(r['start'],r['end'],r['left_boundary_type'],r['right_boundary_type']) for r in single]==[(r['start'],r['end'],r['left_boundary_type'],r['right_boundary_type']) for r in double]
    for mode,n in [('one_end',len(single)),('both_end',sum(r['left_boundary_type']==r['right_boundary_type']=='enzyme' for r in single))]:
        proto={'fragment_selection':{'end_requirement':{'mode':mode},'length_filter':{'min_length':1,'max_length':50}}}
        assert len(filter_fragments(single,proto))==n
print('PASS internal, original-end, both-end and absent cut coordinates.')
