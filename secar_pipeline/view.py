from pathlib import Path
import os
import h5py
import numpy as np
from .common import require_stage

def plot(path,name,output):
    if Path(output).exists():raise FileExistsError(output)
    import tempfile
    os.environ.setdefault('MPLCONFIGDIR',str(Path(tempfile.gettempdir())/'secar_matplotlib'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with h5py.File(path,'r') as f:
        require_stage(f,'histograms');g=f['histograms/'+name];data=g['counts'][()]
        fig,ax=plt.subplots(figsize=(10,6))
        labels=g.attrs['title'].split(';')
        ax.set_title(labels[0]);ax.set_xlabel(labels[1] if len(labels)>1 else '')
        if data.ndim==2:
            from matplotlib.colors import LogNorm
            inner=data[1:-1,1:-1]
            mesh=ax.pcolormesh(g['edges_0'][()],g['edges_1'][()],inner.T,shading='auto',norm=LogNorm(vmin=1,vmax=max(2,int(inner.max()))))
            fig.colorbar(mesh,ax=ax,label='Counts');ax.set_ylabel(labels[2] if len(labels)>2 else '')
        else:ax.stairs(data[1:-1],g['edges_0'][()]);ax.set_ylabel(labels[2] if len(labels)>2 else 'Counts')
        fig.tight_layout();fig.savefig(output,dpi=150);plt.close(fig)

def export_root(path,output):
    """Optional directories/TH histograms export. Not the legacy TList object layout.
    Includes flow-bin contents. Moments are reconstructed from bin centers; original unbinned moments are unavailable.
    """
    if Path(output).exists():raise FileExistsError(output)
    try:
        import uproot
        from uproot.writing.identify import to_TH1x,to_TH2x,to_TAxis
    except ImportError as e:raise ValueError('Optional export requires uproot: python -m pip install uproot') from e
    with h5py.File(path,'r') as f,uproot.recreate(output) as out:
        require_stage(f,'histograms')
        for group in f['histograms']:
            for name,g in f['histograms/'+group].items():
                counts=g['counts'][()].astype(np.float64);axes=[]
                for i in range(counts.ndim):
                    edges=g['edges_'+str(i)][()];axes.append(to_TAxis('xaxis' if i==0 else 'yaxis','',len(edges)-1,float(edges[0]),float(edges[-1])))
                entries=float(g.attrs['entries']);title=g.attrs['title']
                ex=g['edges_0'][()];cx=(ex[:-1]+ex[1:])/2
                if counts.ndim==1:
                    inner=counts[1:-1];sw=float(inner.sum());wx=float(np.dot(inner,cx));wx2=float(np.dot(inner,cx*cx))
                    obj=to_TH1x(name,title,counts,entries,sw,sw,wx,wx2,np.array([],dtype='f8'),axes[0])
                else:
                    ey=g['edges_1'][()];cy=(ey[:-1]+ey[1:])/2;inner=counts[1:-1,1:-1];sw=float(inner.sum())
                    wx=float(np.dot(inner.sum(axis=1),cx));wx2=float(np.dot(inner.sum(axis=1),cx*cx))
                    wy=float(np.dot(inner.sum(axis=0),cy));wy2=float(np.dot(inner.sum(axis=0),cy*cy));wxy=float((inner*cx[:,None]*cy[None,:]).sum())
                    obj=to_TH2x(name,title,counts.T.ravel(),entries,sw,sw,wx,wx2,wy,wy2,wxy,np.array([],dtype='f8'),axes[0],axes[1])
                out[group+'/'+name]=obj

        out['secar_export_metadata']='Counts include flow bins; fEntries preserved; moments reconstructed from bin centers. Grouping uses directories, not TLists.'
