import copy
import json
import unittest
from pathlib import Path
from unittest.mock import patch

import study_audit as engine

DATA=json.loads((Path(__file__).parent/'example-results.json').read_text())
C=DATA['candidates'][0]
KEY='|'.join(C[k] for k in ('circ','mir','gene'))


def evidence():
    survival=dict(endpoint='overall_survival',cohort='TCGA-LUAD+LUSC',split='median',logrank_p=.049)
    fc={'log2fc':.5,'p':.049}
    corr=dict(measured_mature=True,matched=True,n=25,r=-.2,q=.049)
    values = {
        'rank':dict(database='CircNet',context='NSCLC',circ=C['circ'],rank=50),
        'prediction':dict(PITA=True,miRanda=True,TargetScan=True),
        'go':dict(go_ids=['GO:0007165']),
        'signature_survival':dict(survival,analyte='target_signature'),
        'expression':dict(LUAD=fc,LUSC=fc),
        'correlation':dict(LUAD=corr,LUSC=corr),
        'gene_survival':dict(survival,analyte=C['gene']),
        'function':dict(median_split=True,bh_q_by_set={str(i):.049 for i in range(22)})}
    return {k:dict(v,source='test fixture') for k,v in values.items()}


class Tests(unittest.TestCase):
    def test_all_required_and_no_leakage(self):
        result=engine.audit(DATA,{KEY:evidence()})
        self.assertEqual(result['summary']['pass'],1)
        self.assertEqual(result['summary']['unknown'],3)
        for c in result['candidates'][1:]:
            self.assertEqual([k for k,v in c['gates'].items() if v['status']=='pass'],['provenance'])
    def test_wrong_context_and_thresholds(self):
        data=evidence()
        for gate,update,expected in [
            ('rank',{'circ':'wrong'},'unknown'),('rank',{'rank':51},'fail'),
            ('prediction',{'miRanda':1},'unknown'),('prediction',{'miRanda':False},'fail'),
            ('gene_survival',{'analyte':'target_signature'},'unknown'),
            ('gene_survival',{'logrank_p':.05},'fail'),('correlation',{'LUAD':{'q':float('nan')}},'unknown'),
            ('correlation',{'LUAD':{'measured_mature':False}},'fail'),('correlation',{'LUSC':{'r':0}},'fail'),
            ('function',{'bh_q_by_set':{'one':.001}},'unknown'),('go',{'source':''},'unknown'),
            ('go',{'go_ids':[]},'fail'),('expression',{'LUAD':{'p':0.01,'log2fc':-.6}},'fail')]:
            with self.subTest(gate=gate,update=update):
                self.assertEqual(engine.evaluate(gate,data[gate]|update,C),expected)
    def test_both_histologies_and_all_cohorts_required(self):
        base=dict(cohort='TCGA',left_type='mir',right_type='gene',left=C['mir'],right=C['gene'],
                  n=25,rho=-.4,q=.01,status='tested')
        rows=[dict(base,histology='LUAD')]
        discovery={'candidates':[C],'associations':{'tests':rows}}
        def verdict():
            return engine.audit(discovery,{})['candidates'][0]['gates']['correlation']['status']
        self.assertEqual(verdict(),'unknown')
        rows.append(dict(base,histology='LUSC'))
        self.assertEqual(verdict(),'pass')
        rows.append(dict(base,cohort='external',histology='LUAD',rho=.3))
        self.assertEqual(verdict(),'fail')
    def test_public_payload_excludes_free_text(self):
        result=engine.audit(DATA,{KEY:{'rank':{'source':'private source notes','extra':'private annotation'}}})
        packet=engine.public_gate(result['candidates'][0],'rank')
        self.assertNotIn('private',json.dumps(packet))
    @patch.object(engine,'_ask')
    def test_each_gate_reviewed_even_after_critic_hold(self,ask):
        accept={'decision':'accept','reason':'ok'}
        hold={'decision':'hold','reason':'missing'}
        ask.side_effect=[accept,hold]+[accept]*17
        rows=engine.audit(DATA,{})['candidates']
        original=copy.deepcopy(rows)
        result=engine.review_gates(rows)
        self.assertEqual(len(result['history']),9)
        self.assertEqual(result['status'],'held')
        self.assertEqual(ask.call_args.args[1],'xhigh')
        self.assertEqual(rows,original)

if __name__=='__main__':
    unittest.main()
