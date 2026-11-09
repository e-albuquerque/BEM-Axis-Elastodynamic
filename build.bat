@echo off
set PATH=C:\msys64\ucrt64\bin;%PATH%
echo Compiling AXIDIN (Modern Fortran 90 + OpenMP + LAPACK)...
gfortran -O3 -march=native -funroll-loops -fopenmp -fdefault-real-8 -fdefault-double-8 data_mod.f90 solver_mod.f90 io_mod.f90 assembly_mod.f90 main.f90 -o axidin.exe -llapack -lblas
if %ERRORLEVEL% EQU 0 (
    echo Build successful: axidin.exe
) else (
    echo Build failed!
    exit /b %ERRORLEVEL%
)
