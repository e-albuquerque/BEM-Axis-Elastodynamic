!-----------------------------------------------------------------------
! PROGRAM: AXIDIN
!> @brief Solves axisymmetric steady-state (time-harmonic) elastic and
!>        viscoelastic boundary element problems in cylindrical meridian
!>        coordinates (r, z) using constant boundary elements, singular
!>        kernel regularization, OpenMP parallelization, and LAPACK ZGESV.
!>
!>        Original formulation: Ronaldo Carrion & Euclides de Mesquita Neto
!>        (UNICAMP, 2000).
!-----------------------------------------------------------------------
program AXIDIN
    use data_mod
    use io_mod
    use assembly_mod
    use solver_mod
    implicit none

    character(len=256) :: FILEIN, FILEOUT, FILEFFA, FILEFRI
    integer :: narg, i, count_start, count_end, count_rate
    real :: elapsed_sec

    INP    = 15
    IPR    = 16
    IP_FFA = 18
    IP_FRI = 19

    FILEIN  = 'axidin.dat'
    FILEOUT = 's129fm.dat'
    FILEFFA = 's129ffa.dat'
    FILEFRI = 's129fri.dat'

    narg = command_argument_count()
    if (narg >= 1) call get_command_argument(1, FILEIN)
    if (narg >= 2) call get_command_argument(2, FILEOUT)

    open(unit=IPR,    file=trim(FILEOUT), status='UNKNOWN')
    open(unit=IP_FFA, file=trim(FILEFFA), status='UNKNOWN')
    open(unit=IP_FRI, file=trim(FILEFRI), status='UNKNOWN')

    call system_clock(count_start, count_rate)

    write(*, '(A)') '======================================================='
    write(*, '(A)') ' AXIDIN - MEC Viscoelastodinamico Axissimetrico (F90)'
    write(*, '(A)') '======================================================='

    ! 1. Read input data and dynamically allocate arrays
    call INPUTEC(FILEIN)
    write(*, '(A,I4,A,I4,A,I4)') ' Malha carregada: NE = ', NE, &
                                 ', Pontos internos = ', L, &
                                 ', Frequencias = ', NFR

    ! 2. Compute static axisymmetric [A] and [B] matrices (Becker)
    write(*, '(A)') ' Calculando matrizes estaticas axissimetricas (ESTAXI)...'
    call ESTAXI()

    ! 3. Pre-compute Gauss-Legendre rules and azimuthal tables
    call INIT_GAUSSDYN()
    write(*, '(A)') ' Iniciando varredura de frequencias (OpenMP + LAPACK ZGESV)...'

    ! 4. Frequency sweep loop
    do i = 1, NFR
        FR = AFR(i)
        if (mod(i, 10) == 1 .or. i == NFR) then
            write(*, 9001) i, NFR, FR, (real(i) / real(NFR)) * 100.0
        end if

        ! Assemble dynamic [ZH] and [ZG] matrices and form [ZG]{x} = {ZDFI}
        call HGMATEC()

        ! Solve complex linear system via LAPACK ZGESV
        call SLNPD(ZG, ZDFI, 2 * NE)

        ! Recover boundary unknowns and evaluate internal point displacements
        call INTEREC()

        ! Write formatted results and FRF data
        call OUTPTEC()
    end do

    call system_clock(count_end)
    elapsed_sec = real(count_end - count_start) / real(count_rate)

    write(*, '(A)') '======================================================='
    write(*, '(A,F8.2,A)') ' Calculo concluido com sucesso em ', elapsed_sec, ' segundos.'
    write(*, '(A)') '======================================================='

    ! 5. Clean up memory and close files
    call deallocate_arrays()

    close(IPR)
    close(IP_FFA)
    close(IP_FRI)

9001 format(' -> Frequencia ', I3, '/', I3, ' (w = ', F9.5, ' rad/s) [', F5.1, '%]')
end program AXIDIN
