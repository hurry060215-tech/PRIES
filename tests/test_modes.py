import numpy as np
import pytest
from test_contrast import prepare
from predict import predict_file

def test_prior_zero_channel_and_confirmed_parallel_differ():
    m,y = prepare()
    fit=m.predict(y)
    fit.coefficients.loc['d']=0
    assert np.linalg.norm(fit.deviation_prediction)>0
    np.testing.assert_allclose(fit.intervene('d'),0,atol=1e-12)
    with pytest.raises(ValueError,match='applied'):
        fit.intervene('d',mode='parallel')
    np.testing.assert_allclose(fit.intervene('d',mode='parallel',applied=True),-fit.deviation_prediction/2,atol=1e-12)
    with pytest.raises(ValueError):
        fit.intervene('a',mode='other')

def test_close_and_omit_keep_one_fit(tmp_path):
    m,y=prepare()
    fit=m.predict(y)
    before=fit.prediction.copy()
    for k in ['a','d']:
        mask=m.membership==m.candidates.get_loc(k)
        change=-np.outer(fit.evaluation_signatures[k],fit.coefficients.loc[k])-fit._r_e[:,mask]@fit.deviation_coefficients.values[mask]
        np.testing.assert_allclose(fit.intervene(k),change,atol=1e-12)
        np.testing.assert_allclose(fit.intervene(k,mode='parallel',applied=True),fit.omission(k),atol=1e-12)
    assert before.equals(fit.prediction)
    m.save(tmp_path/'m.npz')
    y.to_csv(tmp_path/'q.tsv',sep='\t',index_label='gene')
    d=predict_file(tmp_path/'m.npz',tmp_path/'q.tsv',tmp_path/'out',['a'],close=['a'])
    assert d['omissions'][0]['mode']=='parallel' and d['closures'][0]['mode']=='channel'
    assert (tmp_path/'out/close_01_change.tsv').exists()
