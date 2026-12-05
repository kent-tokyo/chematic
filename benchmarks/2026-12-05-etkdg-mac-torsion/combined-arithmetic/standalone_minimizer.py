import ctypes as c,json,os
lib=c.CDLL(os.environ["ETKDG_STANDALONE_DYLIB"]);solve=lib.optimize
solve.argtypes=[c.POINTER(c.c_double),c.c_size_t,c.POINTER(c.c_size_t),c.POINTER(c.c_double),c.POINTER(c.c_int),c.c_size_t,c.c_uint];solve.restype=c.c_int
def minimize(pos,terms,n):
 a=(c.c_double*len(pos))(*pos);idx=(c.c_size_t*(4*len(terms)))(*(i for t in terms for i in t['atomIndices']));fc=(c.c_double*(6*len(terms)))(*(i for t in terms for i in t['V']));sg=(c.c_int*(6*len(terms)))(*(i for t in terms for i in t['signs']));status=solve(a,len(pos),idx,fc,sg,len(terms),n);return status,list(a)
