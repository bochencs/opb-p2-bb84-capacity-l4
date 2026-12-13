import json
from pathlib import Path
from search import math, np


def standard_basis(rows):
    size = rows.shape[1]-1
    choose = math.comb
    rotation = np.empty((size+1,size+1),complex)
    for weight in range(size+1):
        for index in range(size+1):
            coefficient = sum((-1)**count * choose(index,count)*choose(size-index,weight-count)
                              for count in range(weight+1))
            rotation[index,weight] = (1j**weight * coefficient * 2**(-size/2)
                                      * math.sqrt(choose(size,index)/choose(size,weight)))
    assert np.linalg.norm(rotation.conj().T @ rotation - np.eye(size+1)) < 1e-12
    return rows @ rotation


def export(channel, noise, seed, directory='submission'):
    rows = np.zeros((2,65))
    rows[0,::3], rows[1,1::3] = seed[:22], seed[22:]
    standard = standard_basis(rows)
    doc = dict(n=64,q=str(noise),rows=np.stack([standard.real,standard.imag],axis=-1).tolist())
    Path(directory).mkdir(exist_ok=True)
    (Path(directory)/(channel+'.json')).write_text(json.dumps(doc,indent=2)+'\n')
