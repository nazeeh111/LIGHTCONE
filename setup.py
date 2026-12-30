"""Compile the C ABI libraries for wheel installations. No Python C API bindings."""
import sys
from setuptools import Extension,setup
from setuptools.command.build_ext import build_ext


class NativeBuild(build_ext):
    def build_extensions(self):
        if sys.platform=='darwin' and '.mm' not in self.compiler.src_extensions:
            self.compiler.src_extensions.append('.mm')
        super().build_extensions()


def native(name,src,frameworks=(),objc=False):
    flags=['-std=c++20','-O3','-pthread']
    link=['-pthread']
    if objc:
        flags.extend(['-fobjc-arc'])
    if sys.platform=='darwin':
        for framework in frameworks:
            link+=['-framework',framework]
    return Extension('lightcone._'+name,[src],include_dirs=['include'],
                     language='c++',extra_compile_args=flags,extra_link_args=link)


modules=[native('engine','src/pivots.cpp',['Accelerate']),native('wave','src/wave.cpp'),
         native('cpu','src/relax.cpp')]
if sys.platform=='darwin':
    modules.extend(native(n,'src/'+n+'.mm',['Metal','Foundation'],True) for n in ('metal','meter'))

setup(ext_modules=modules,cmdclass={'build_ext':NativeBuild})
