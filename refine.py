from search import kernel, np, fit, negentropy, objective
from scipy.sparse import vstack
from export import export


def reduced(size, noise, channel, period=3, gap=1):
    transform, dims = kernel(size, noise, channel)
    grid = np.arange(size+1)
    select = [grid[residue::period] for residue in [0,gap]]
    active = np.concatenate(select)
    tags = np.repeat([0,1],list(map(len,select)))
    pairs = (active[:,None]*(size+1)+active).ravel()
    transform = transform[:,pairs].tocoo()
    blocks, counts = [], []
    for joint in [True,False]:
        lookup = np.zeros((sum(dim**2 for dim in dims),2,2),dtype=int)
        pos, offset = 0,0
        for dim in dims:
            for sector in range(period):
                labels = np.arange(dim*(2 if joint else 1))
                labels = labels[(labels%dim-gap*(labels//dim))%period==sector]
                width = len(labels)
                if not width:
                    continue
                counts.append((width,1 if joint else -1))
                indices = pos+(labels[:,None]%dim)*dim+labels%dim
                target = offset+np.arange(width**2).reshape(width,width)
                if joint:
                    lookup[indices,labels[:,None]//dim,labels//dim] = target
                else:
                    lookup[indices,0,0] = lookup[indices,1,1] = target
                offset += width**2
            pos += dim**2
        left, right = tags[transform.col//len(tags)], tags[transform.col%len(tags)]
        use = (left==right) | joint
        rows = lookup[transform.row,left,right]
        blocks.append(type(transform)((transform.data[use],(rows[use],transform.col[use])),shape=(offset,len(pairs))))
    mapping = vstack(blocks,format='csr')
    def evaluate(vector):
        norm = np.linalg.norm(vector)
        unit = vector.ravel()/norm
        data = mapping @ np.outer(unit,unit).ravel()
        pos, value = 0,0.
        for width, sign in counts:
            part = data[pos:pos+width**2].reshape(width,width)
            result, grad = negentropy(part)
            value += sign*result
            part[:] = sign*grad
            pos += width**2
        grad = (mapping.T @ data).reshape(len(unit),-1) @ unit
        return value, 2*(grad-value*unit)/norm
    return evaluate, active, tags


def optimize(channel, path, directory):
    size = 64
    seed = None
    for index, noise in enumerate(path):
        evaluate, active, tags = reduced(size,noise,channel)
        if seed is None:
            seed = np.exp(-((active-15)/13)**2)*(1+.65*tags)
        scale, steps = (1e4,500) if index < 4 else (1000,350)
        val, seed = fit(evaluate,seed,scale,steps)
        print(channel, noise, val, flush=True)
    rows = np.zeros((2,size+1))
    rows[tags,active] = seed
    full, _ = objective(size,noise,channel)(rows)
    if abs(val-full) > 1e-12 or full < 4e-11:
        raise ArithmeticError(f'Check numerical margin: {val} vs {full}')
    export(channel,noise,seed,directory)


if __name__ == '__main__':
    optimize('bb84', [.123,.1234,.1235,.12355,.12356,.1235603], 'rebuilt')
    optimize('2pauli', [.122,.1224,.1225,.12255,.122575,.122577,.122578], 'rebuilt')
