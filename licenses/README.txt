License copies shipped with the prebuilt package
预编译包内的许可证副本
================================================================================

This directory exists so that a binary-only download still carries the licence
texts its components require.  Users who build from source do not need these
files —— the compiler and the source tree already provide them.
本目录仅为「只下预编译包」的用户准备，使其一并拿到各组件的许可文本；
自源码编译者无需这些文件。

File / 文件                              Applies to / 对应组件
--------------------------------------------------------------------------------
Apache-2.0-libDelhommeau.txt        libDelhommeau (Green function library)
                                    code compiled into NemohAll.exe / QTFall.exe
                                    Apache License 2.0, sec. 4(a) requires the copy.
                                    Source: github.com/capytaine/libDelhommeau
                                    Identical to external/libDelhommeau/LICENSE.

OpenBLAS-BSD-3-Clause.txt           openblas.dll —— OpenBLAS 0.3.34
                                    (DYNAMIC_ARCH, pthreads build)
                                    BSD 3-Clause: the copyright notice, the three
                                    conditions and the disclaimer must accompany
                                    binary redistribution.
                                    Source: github.com/OpenMathLib/OpenBLAS

GCC-Runtime-Library-Exception.txt   libgcc_s_seh-1.dll, libgfortran-5.dll,
                                    libgomp-1.dll, libquadmath-0.dll,
                                    libwinpthread-1.dll
                                    MinGW-w64 / GNU Fortran 16.2.0 runtime
                                    (conda-forge build).  The GCC Runtime Library
                                    Exception permits redistribution inside
                                    programs under any licence.

Not covered here / 不在此列的组件
--------------------------------------------------------------------------------
  GPLv3 (the program itself)          -> ../LICENSE.txt, full text
  external/linear_interpolation_module.f90 (BSD, Jacob Williams)
                                      -> no licence text is published with the
                                         file upstream; see THIRD_PARTY_NOTICES
                                         section 3.1
  external/MBESSEL.f90, MROMBERG.f90  -> no separate licence declaration upstream;
                                         see THIRD_PARTY_NOTICES section 3.2

================================================================================
 These copies are verbatim texts obtained from each project's own repository,
 except for this index page.  Do not edit them.
 以上文本均取自各组件自己的仓库，未作改动；本索引页除外。
================================================================================
