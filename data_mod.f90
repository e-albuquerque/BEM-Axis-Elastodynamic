!-----------------------------------------------------------------------
! MODULE: data_mod
!> @brief Global parameters, material properties, quadrature tables, and
!>        dynamically allocated arrays for the Axisymmetric Steady-State
!>        Viscoelastodynamic BEM solver (AXIDIN).
!-----------------------------------------------------------------------
module data_mod
    implicit none

    ! File unit numbers and problem title
    integer :: INP = 15
    integer :: IPR = 16
    integer :: IP_FFA = 18
    integer :: IP_FRI = 19
    character(len=80) :: TITULO

    ! Problem dimensions and control integers
    integer :: NE = 0        ! Number of constant boundary elements
    integer :: NEXTRS = 0    ! Number of element extreme points (NE + 1)
    integer :: NNODES = 0    ! Number of collocation nodes (NE)
    integer :: NELEMS = 0    ! Number of elements in static assembly (NE)
    integer :: L = 0         ! Number of internal points
    integer :: NGAUSS = 4    ! Gauss points for static axisymmetric integration
    integer :: NFR = 0       ! Number of excitation frequencies
    integer :: DOF_MON = 100 ! Monitored boundary DOF for FRF output

    ! Mathematical and material constants
    real :: PI
    real :: E, XNU, XMU
    real :: RGE, RNU, RHO, DAM, FR, RMU, W_REF
    complex :: ZGE, ZCS, ZCP

    ! Frequency-dependent and static 3D fundamental solution constants
    complex :: ZWI_C, ZC0_C, ZC1_C, ZC2_C, ZKP_C, ZKS_C, INV_ZKP_C, INV_ZKS_C
    real :: C1_STAT, C2_STAT, C3_STAT, C4_STAT, FAC_4PI

    ! Static Gauss-Legendre / Log-Gauss tables and elliptic polynomial coefficients
    real :: XG(16), CG(16), XGL(16), CGL(16)
    real :: AA1(5), BB1(5), CC1(5), DD1(5)

    ! Pre-computed dynamic Gauss-Legendre points, weights, and azimuthal tables
    real :: GPG(16), WTG(16)
    real :: GPT64(64), WTT64(64), COSTET64(64), SINTET64(64), SJAC64(64)
    real :: GPT128(128), WTT128(128), COSTET128(128), SINTET128(128), SJAC128(128)

    ! Dynamically allocated geometry and boundary condition arrays
    real, allocatable :: CX(:), CZ(:)       ! Extreme point coordinates (NE + 1)
    real, allocatable :: CXM(:), CZM(:)     ! Collocation midpoint coordinates (NE)
    integer, allocatable :: NODE1(:)        ! Element-to-node connectivity (NE)
    real, allocatable :: CXI(:), CZI(:)     ! Internal point coordinates (max(L, 1))
    integer, allocatable :: KODE(:)         ! BC code (0 = displacement, 1 = traction) (2*NE)
    real, allocatable :: FI(:)              ! Prescribed BC values (2*NE)
    real, allocatable :: AFR(:)             ! Excitation frequencies (max(NFR, 1))

    ! Static axisymmetric BEM matrices [A] (H_stat) and [B] (G_stat)
    real, allocatable :: A_STAT(:,:), B_STAT(:,:)
    real, allocatable :: A11(:), A12(:), A21(:), A22(:)
    real, allocatable :: B11(:), B12(:), B21(:), B22(:)
    real, allocatable :: BN1(:), BN2(:)

    ! Dynamic complex BEM matrices and solution vectors
    complex, allocatable :: ZH(:,:), ZG(:,:)
    complex, allocatable :: ZFI(:), ZDFI(:)
    complex, allocatable :: ZDSOL(:)

contains

    !-------------------------------------------------------------------
    !> @brief Allocates all dynamic arrays based on NE, L, and NFR.
    !-------------------------------------------------------------------
    subroutine allocate_arrays()
        integer :: nn, npm, nfm

        NEXTRS = NE + 1
        NNODES = NE
        NELEMS = NE
        nn  = 2 * NE
        npm = max(L, 1)
        nfm = max(NFR, 1)

        allocate(CX(NEXTRS), CZ(NEXTRS))
        allocate(CXM(NE), CZM(NE))
        allocate(NODE1(NE))
        allocate(CXI(npm), CZI(npm))
        allocate(KODE(nn), FI(nn))
        allocate(AFR(nfm))

        allocate(A_STAT(nn, nn), B_STAT(nn, nn))
        allocate(A11(NE), A12(NE), A21(NE), A22(NE))
        allocate(B11(NE), B12(NE), B21(NE), B22(NE))
        allocate(BN1(NE), BN2(NE))

        allocate(ZH(nn, nn), ZG(nn, nn))
        allocate(ZFI(nn), ZDFI(nn))
        allocate(ZDSOL(2 * npm))

        CX = 0.0; CZ = 0.0
        CXM = 0.0; CZM = 0.0
        NODE1 = 0
        CXI = 0.0; CZI = 0.0
        KODE = 0; FI = 0.0
        AFR = 0.0
        A_STAT = 0.0; B_STAT = 0.0
        A11 = 0.0; A12 = 0.0; A21 = 0.0; A22 = 0.0
        B11 = 0.0; B12 = 0.0; B21 = 0.0; B22 = 0.0
        BN1 = 0.0; BN2 = 0.0
        ZH = (0.0, 0.0); ZG = (0.0, 0.0)
        ZFI = (0.0, 0.0); ZDFI = (0.0, 0.0)
        ZDSOL = (0.0, 0.0)
    end subroutine allocate_arrays

    !-------------------------------------------------------------------
    !> @brief Deallocates all dynamic arrays.
    !-------------------------------------------------------------------
    subroutine deallocate_arrays()
        if (allocated(CX))     deallocate(CX, CZ, CXM, CZM, NODE1)
        if (allocated(CXI))    deallocate(CXI, CZI, KODE, FI, AFR)
        if (allocated(A_STAT)) deallocate(A_STAT, B_STAT)
        if (allocated(A11))    deallocate(A11, A12, A21, A22)
        if (allocated(B11))    deallocate(B11, B12, B21, B22, BN1, BN2)
        if (allocated(ZH))     deallocate(ZH, ZG, ZFI, ZDFI, ZDSOL)
    end subroutine deallocate_arrays

end module data_mod
