import os
for key in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import math
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import csr_matrix


def kernel(size, noise, channel):
    beta = 2 * noise * (1 - noise if channel == 'bb84' else 1)
    alpha, gamma = 1 - beta, 1 - 2 * noise
    det = [alpha * beta, alpha**2 + beta**2 - gamma**2, alpha * beta]
    choose = np.array([float(math.comb(size, idx)) for idx in range(size+1)])
    poly = np.ones((1, 1, 1))
    weights, indices, offsets, dims = [], [], [0], []
    for degree in range(size+1):
        if degree:
            low = np.sqrt(np.arange(degree, 0, -1) / degree)
            high = low[::-1]
            new = np.zeros((degree+1,)*3)
            for start, factor, left, right in [(0, alpha, low, low), (1, beta, low, low),
                                                (0, beta, high, high), (1, alpha, high, high),
                                                (1, gamma, low, high), (0, gamma, high, low)]:
                row, col = int(left is high), int(right is high)
                new[row:row+degree, col:col+degree, start:start+degree] += (factor * np.outer(left, right))[:,:,None] * poly
            poly = new
        if (size-degree)%2:
            continue
        pairs = (size-degree)//2
        mult = math.comb(size,pairs) - (math.comb(size,pairs-1) if pairs else 0)
        block = poly
        for _ in range(pairs):
            new = np.zeros((*block.shape[:2],block.shape[2]+2))
            for shift, factor in enumerate(det):
                new[:,:,shift:shift+block.shape[2]] += factor * block
            block = new
        row, col, ket = np.nonzero(block)
        bra = ket + row - col
        weights.append(block[row,col,ket]*mult/np.sqrt(choose[bra]*choose[ket]))
        indices.append(bra*(size+1)+ket)
        offsets.extend(offsets[-1]+np.cumsum(np.count_nonzero(block,axis=2).ravel()))
        dims.append(degree+1)
    return csr_matrix((np.concatenate(weights),np.concatenate(indices),offsets),shape=(len(offsets)-1,(size+1)**2)),dims


def negentropy(matrix):
    values, vectors = np.linalg.eigh(matrix)
    logs = np.log2(np.maximum(values,1e-24))
    return values @ logs, (vectors*logs) @ vectors.T


def objective(size, noise, channel):
    transform, dims = kernel(size, noise, channel)
    adjoint = transform.T
    def evaluate(rows):
        norm = np.linalg.norm(rows)
        rows = rows / norm
        data = transform @ np.einsum('ai,bj->ijab',rows,rows).reshape(-1,4)
        value, pos = 0., 0
        for dim in dims:
            part = data[pos:pos+dim**2].reshape(dim,dim,2,2)
            joint = part.transpose(2,0,3,1).reshape(2*dim,2*dim)
            result, grad = negentropy(joint)
            out, diff = negentropy(part[:,:,0,0]+part[:,:,1,1])
            value += result-out
            grad[:dim,:dim] -= diff
            grad[dim:,dim:] -= diff
            part[:] = grad.reshape(2,dim,2,dim).transpose(1,3,0,2)
            pos += dim**2
        back = (adjoint @ data).reshape(size+1,size+1,2,2)
        gradient = 2*(np.einsum('ijab,bj->ai',back,rows)-value*rows)/norm
        return value, gradient
    return evaluate


def fit(evaluate, seed, scale=1e5, steps=300):
    def loss(flat):
        value, grad = evaluate(flat.reshape(seed.shape))
        return -scale*value, -scale*grad.ravel()
    opt = minimize(loss,seed.ravel(),jac=True,method='BFGS',options={'gtol':1e-8,'maxiter':steps})
    return -opt.fun/scale,opt.x.reshape(seed.shape)/np.linalg.norm(opt.x)
