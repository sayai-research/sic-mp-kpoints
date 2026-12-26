"""One model per process. Print fresh fixed-geometry predictions to stdout."""
import os,sys,hashlib,csv,json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent
data=HERE.parent/'data'
with (HERE/'training.csv').open() as f:MODELS={r['model']:r['checkpoint'] for r in csv.DictReader(f)}
with (data/'model_inputs.csv').open() as f:hashes={r['model']:r['weight_sha256'] for r in csv.DictReader(f)}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
MACE_SHA=hashes['mace']
def predictor(m,path):
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
        os.environ[key]='1'
    import torch
    torch.set_num_threads(1)
    torch.manual_seed(0)
    if m=='chgnet':
        import chgnet
        from chgnet.model.model import CHGNet
        from pymatgen.core import Structure
        p=next((Path(chgnet.__file__).parent/'pretrained/0.3.0').glob('*.pth.tar'))
        model=CHGNet.load(model_name=MODELS[m],use_device='cpu')
        if not model.is_intensive:
            raise ValueError('CHGNet must predict eV/atom')
        def energy(sym,cell,abc):
            return float(model.predict_structure(Structure(cell,sym,abc),task='e')['e'])
    else:
        from ase import Atoms
        if m=='mace':
            from mace.calculators import mace_mp
            from mace.calculators.foundations_models import download_mace_mp_checkpoint
            p=path or Path(download_mace_mp_checkpoint(MODELS[m]))
            if sha(p)!=MACE_SHA:
                raise ValueError('MACE weight differs from M1. Check the local weight path')
            model=mace_mp(model=str(p),device='cpu',default_dtype='float64',dispersion=False)
        else:
            from sevenn.calculator import SevenNetCalculator
            from sevenn._const import SEVENNET_0_11Jul2024
            p=path if m=="omat" else Path(SEVENNET_0_11Jul2024)
            if sha(p)!=hashes[m]:raise ValueError("checkpoint")
            model=SevenNetCalculator(model=str(p),device='cpu')
        def energy(sym,cell,abc):
            atoms=Atoms(sym,cell=cell,scaled_positions=abc,pbc=True)
            atoms.calc=model
            return float(atoms.get_potential_energy())/len(atoms)
    return energy,sha(p)

if __name__=='__main__':
    if len(sys.argv)<2 or sys.argv[1] not in MODELS:sys.exit('choose mace, chgnet, sevenn or omat')
    m=sys.argv[1]
    path=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else None
    if m=='omat' and path is None:sys.exit('supply official checkpoint_sevennet_omat.pth path')
    fn,h=predictor(m,path)
    if h!=hashes[m]:raise ValueError('Checkpoint mismatch')
    entries=json.loads((data/'three.json').read_text())
    def calc(s):
        return fn([i['label'] for i in s['sites']],s['lattice']['matrix'],[i['abc'] for i in s['sites']])
    y,z,x=[calc(entries[k]) for k in ['mp-11714','mp-7631','mp-624397']]
    g=json.loads((data/'c3hex.json').read_text())
    c=fn(g['symbols'],g['cell_A'],g['scaled_positions'])
    print('eV/atom (4H,6H,33R,3C)',y,z,x,c)
    print('meV/atom (D,33R-4H,33R-3C)',1000*((x-y)-9/11*(z-y)),1000*(x-y),1000*(x-c))
