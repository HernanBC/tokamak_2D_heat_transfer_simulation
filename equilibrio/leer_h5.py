
import ctypes as C
from ctypes.util import find_library
import os
import numpy as np


def leer(ruta):
    try:
        import h5py
    except ImportError:
        return leer_hdf5_debian(ruta)
    with h5py.File(ruta) as f:
        return tuple(f['mesh/'+n][...] for n in ('r','lc','reg'))


def leer_hdf5_debian(ruta):
    # Alternativa de lectura usando la biblioteca HDF5 serial de Debian. Esto para aprovechar el entorno donde se esta ejecutando el cual es un entrono Debian. 
    h = C.CDLL(find_library('hdf5_serial') or 'libhdf5_serial.so')
    hl = C.CDLL(find_library('hdf5_serial_hl') or 'libhdf5_serial_hl.so')
    hid = C.c_int64
    h.H5Fopen.argtypes = [C.c_char_p, C.c_uint, hid]
    h.H5Fopen.restype = hid
    archivo = hid(h.H5Fopen(os.fsencode(ruta), 0, 0))
    if archivo.value < 0:
        raise OSError(ruta)
    datos = []
    try:
        for nombre, tipo, dtype in [('r','double',np.float64),('lc','int',np.int32),('reg','int',np.int32)]:
            path = ('/mesh/'+nombre).encode()
            rango = C.c_int()
            if hl.H5LTget_dataset_ndims(archivo,path,C.byref(rango)) < 0:
                raise ValueError(nombre)
            dims = (C.c_uint64*rango.value)()
            if hl.H5LTget_dataset_info(archivo,path,dims,None,None) < 0:
                raise ValueError(nombre)
            a = np.empty(tuple(dims),dtype)
            if getattr(hl,'H5LTread_dataset_'+tipo)(archivo,path,C.c_void_p(a.ctypes.data)) < 0:
                raise OSError(nombre)
            datos.append(a)
    finally:
        h.H5Fclose(archivo)
    return tuple(datos)
