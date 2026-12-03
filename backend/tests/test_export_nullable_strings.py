"""Exporting a dataset whose strings are pandas' nullable string arrays.

anndata reads an index or column stored as ``nullable-string-array`` (what
anndataR writes for a converted Seurat object) back as a pandas ``string``
array and then refuses to write it unless a global setting is switched on.
The export has to write whatever is loaded, and write it in the classic
encoding every anndata version reads.
"""

import warnings

import anndata
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from skopia.adaptor import DataAdaptor


def _adata(n=120, g=30):
    rng = np.random.default_rng(0)
    X = csr_matrix(rng.poisson(2, (n, g)).astype(np.float32))
    obs = pd.DataFrame(
        {'ct': pd.Categorical(rng.choice(['a', 'b', 'c'], n))},
        index=pd.Index([f'c{i}' for i in range(n)], dtype='string'))
    var = pd.DataFrame(index=pd.Index([f'g{i}' for i in range(g)], dtype='string'))
    return anndata.AnnData(X=X, obs=obs, var=var)


def _adaptor(ad=None):
    return DataAdaptor("x.h5ad", adata=_adata() if ad is None else ad)


def _export(a, tmp_path, name='out.h5ad'):
    path = tmp_path / name
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        a.prepare_export_with_lines().write_h5ad(path)
    return path


def _encoding(path, key):
    with h5py.File(path, 'r') as h:
        return h[key].attrs['encoding-type']


def test_string_typed_obs_and_var_names_are_written_as_plain_strings(tmp_path):
    a = _adaptor()
    path = _export(a, tmp_path)
    back = anndata.read_h5ad(path)
    assert list(back.obs_names) == [f'c{i}' for i in range(120)]
    assert list(back.var_names) == [f'g{i}' for i in range(30)]
    # 'string-array' is the encoding anndata has always read; the nullable one
    # needs anndata 0.11 or later
    assert _encoding(path, 'obs/_index') == 'string-array'
    assert _encoding(path, 'var/_index') == 'string-array'


def test_export_leaves_the_loaded_dataset_as_it_was(tmp_path):
    a = _adaptor()
    _export(a, tmp_path)
    assert isinstance(a.adata.obs.index.dtype, pd.StringDtype)
    assert isinstance(a.adata.var.index.dtype, pd.StringDtype)


def test_the_index_name_survives(tmp_path):
    ad = _adata()
    ad.var.index.name = 'gene'
    back = anndata.read_h5ad(_export(_adaptor(ad), tmp_path))
    assert back.var.index.name == 'gene'


def test_string_typed_columns_keep_their_values_and_their_gaps(tmp_path):
    ad = _adata()
    barcodes = pd.array([f'bc{i}' for i in range(ad.n_obs)], dtype='string')
    barcodes[3] = pd.NA
    ad.obs['barcode'] = barcodes
    ad.var['gene_id'] = pd.array([f'ENSG{i:05d}' for i in range(ad.n_vars)], dtype='string')
    back = anndata.read_h5ad(_export(_adaptor(ad), tmp_path))
    got = back.obs['barcode']
    assert pd.isna(got.iloc[3])
    assert [str(v) for v in got.drop(got.index[3])] == [f'bc{i}' for i in range(ad.n_obs) if i != 3]
    assert [str(v) for v in back.var['gene_id']] == [f'ENSG{i:05d}' for i in range(ad.n_vars)]


def test_a_frame_in_obsm_follows_the_cell_names(tmp_path):
    ad = _adata()
    ad.obsm['scores'] = pd.DataFrame({'s1': np.arange(ad.n_obs, dtype=np.float64)}, index=ad.obs.index)
    back = anndata.read_h5ad(_export(_adaptor(ad), tmp_path))
    assert list(back.obsm['scores'].index) == list(back.obs_names)
    assert back.obsm['scores']['s1'].tolist() == list(range(ad.n_obs))


def test_raw_gene_names_and_string_arrays_in_uns_are_written(tmp_path):
    ad = _adata()
    ad.raw = ad.copy()
    ad.uns['features'] = pd.array(['g1', 'g2'], dtype='string')
    ad.uns['nested'] = {'labels': pd.array(['x', 'y', 'z'], dtype='string')}
    a = _adaptor(ad)
    back = anndata.read_h5ad(_export(a, tmp_path))
    assert list(back.raw.var_names) == [f'g{i}' for i in range(30)]
    assert isinstance(a.adata.raw.var.index.dtype, pd.StringDtype)  # the live copy is untouched
    assert [str(v) for v in back.uns['features']] == ['g1', 'g2']
    assert [str(v) for v in back.uns['nested']['labels']] == ['x', 'y', 'z']


def test_metacells_of_such_a_dataset_export(tmp_path):
    # the reported case: the metacell dataset takes the source's .var as it is
    a = _adaptor()
    compute, finish = a.prepare_metacells(mode='annotation', group_by=['ct'])
    _, metacells = finish(compute())
    assert isinstance(metacells.var.index.dtype, pd.StringDtype)
    back = anndata.read_h5ad(_export(DataAdaptor("mc.h5ad", adata=metacells), tmp_path))
    assert back.n_obs == 3
    assert list(back.var_names) == [f'g{i}' for i in range(30)]
