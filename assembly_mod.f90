!-----------------------------------------------------------------------
! MODULE: assembly_mod
!> @brief Static axisymmetric BEM assembly (Becker, 1992), dynamic 3D
!>        fundamental solutions with azimuthal integration, singular
!>        kernel regularization, and OpenMP-parallel matrix assembly.
!-----------------------------------------------------------------------
module assembly_mod
    use data_mod
    implicit none

    ! Module-scoped work variables for static axisymmetric integration
    integer, private :: NODEP, NODEQ, IELEMQ, ISELF, ILOG
    real, private :: XP, YP, XQ, YQ, FN1, FN2, S1_LOG, XNORM, YNORM, XJACOB
    real, private :: UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY
    real, private :: AM, ELLIPK, ELLIPE

contains

    !===================================================================
    ! DYNAMIC QUADRATURE INITIALIZATION
    !===================================================================

    !-------------------------------------------------------------------
    !> @brief Pre-computes 16-, 64-, and 128-point Gauss-Legendre rules
    !>        and azimuthal coordinate transformation tables once.
    !-------------------------------------------------------------------
    subroutine INIT_GAUSSDYN()
        integer :: jj
        real :: teta

        call GAULEG(-1.0, 1.0, GPG, WTG, 16)
        call GAULEG(-1.0, 1.0, GPT64, WTT64, 64)
        call GAULEG(-1.0, 1.0, GPT128, WTT128, 128)

        do jj = 1, 64
            teta = (PI / 2.0) * ((GPT64(jj) + 1.0)**2)
            SJAC64(jj)   = PI * (GPT64(jj) + 1.0)
            COSTET64(jj) = cos(teta)
            SINTET64(jj) = sin(teta)
        end do

        do jj = 1, 128
            teta = (PI / 2.0) * ((GPT128(jj) + 1.0)**2)
            SJAC128(jj)   = PI * (GPT128(jj) + 1.0)
            COSTET128(jj) = cos(teta)
            SINTET128(jj) = sin(teta)
        end do
    end subroutine INIT_GAUSSDYN

    !-------------------------------------------------------------------
    !> @brief Computes N-point Gauss-Legendre abscissas X and weights W
    !>        on interval [X1, X2].
    !-------------------------------------------------------------------
    subroutine GAULEG(X1, X2, X, W, N)
        integer, intent(in) :: N
        real, intent(in) :: X1, X2
        real, intent(out) :: X(N), W(N)
        real, parameter :: EPS = 3.0d-14
        integer :: i, j, m
        real :: xm, xl, z, z1, p1, p2, p3, pp

        m  = (N + 1) / 2
        xm = 0.5 * (X2 + X1)
        xl = 0.5 * (X2 - X1)

        do i = 1, m
            z = cos(3.141592654d0 * (i - 0.25d0) / (N + 0.5d0))
            do
                p1 = 1.0
                p2 = 0.0
                do j = 1, N
                    p3 = p2
                    p2 = p1
                    p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
                end do
                pp = N * (z * p1 - p2) / (z * z - 1.0)
                z1 = z
                z  = z1 - p1 / pp
                if (abs(z - z1) <= EPS) exit
            end do
            X(i)         = xm - xl * z
            X(N + 1 - i) = xm + xl * z
            W(i)         = 2.0 * xl / ((1.0 - z * z) * pp * pp)
            W(N + 1 - i) = W(i)
        end do
    end subroutine GAULEG

    !===================================================================
    ! DYNAMIC MATRIX ASSEMBLY AND INTERNAL POINTS
    !===================================================================

    !-------------------------------------------------------------------
    !> @brief Computes dynamic [ZH] and [ZG] matrices for current FR
    !>        using OpenMP parallelization over collocation nodes, and
    !>        applies boundary conditions to form [ZG]{x} = {ZDFI}.
    !-------------------------------------------------------------------
    subroutine HGMATEC()
        integer :: i, j, kk, nn
        complex :: zch
        complex :: zh1(3,3), zg1(3,3), zhdif(3,3), zgdif(3,3)

        ! Update frequency-dependent wave numbers for current FR
        ZWI_C     = cmplx(0.0, FR)
        ZKP_C     = -ZWI_C / ZCP
        ZKS_C     = -ZWI_C / ZCS
        INV_ZKP_C = (1.0, 0.0) / ZKP_C
        INV_ZKS_C = (1.0, 0.0) / ZKS_C

        ! Copy prescribed boundary conditions into complex vector ZFI
        do i = 1, NE
            ZFI(2*i - 1) = cmplx(FI(2*i - 1), 0.0)
            ZFI(2*i)     = cmplx(FI(2*i),     0.0)
        end do

        ! Assemble [ZH] and [ZG] in parallel across columns (j) to avoid cache false sharing
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i, j, kk, zh1, zg1, zhdif, zgdif) SCHEDULE(DYNAMIC)
        do j = 1, NE
            kk = j + 1
            do i = 1, NE
                if (i /= j) then
                    call EXTIEDC(CXM(i), CZM(i), CX(j), CZ(j), CX(kk), CZ(kk), zh1, zg1)

                    ZH(2*i - 1, 2*j - 1) = zh1(1, 1)
                    ZH(2*i - 1, 2*j)     = zh1(1, 3)
                    ZH(2*i,     2*j - 1) = zh1(3, 1)
                    ZH(2*i,     2*j)     = zh1(3, 3)

                    ZG(2*i - 1, 2*j - 1) = zg1(1, 1)
                    ZG(2*i - 1, 2*j)     = zg1(1, 3)
                    ZG(2*i,     2*j - 1) = zg1(3, 1)
                    ZG(2*i,     2*j)     = zg1(3, 3)
                else
                    call SINGC(CX(j), CZ(j), CX(kk), CZ(kk), zhdif, zgdif)

                    ZH(2*i - 1, 2*j - 1) = zhdif(1, 1) + cmplx(A_STAT(2*i - 1, 2*j - 1), 0.0)
                    ZH(2*i - 1, 2*j)     = zhdif(1, 3) + cmplx(A_STAT(2*i - 1, 2*j),     0.0)
                    ZH(2*i,     2*j - 1) = zhdif(3, 1) + cmplx(A_STAT(2*i,     2*j - 1), 0.0)
                    ZH(2*i,     2*j)     = zhdif(3, 3) + cmplx(A_STAT(2*i,     2*j),     0.0)

                    ZG(2*i - 1, 2*j - 1) = zgdif(1, 1) + cmplx(B_STAT(2*i - 1, 2*j - 1), 0.0)
                    ZG(2*i - 1, 2*j)     = zgdif(1, 3) + cmplx(B_STAT(2*i - 1, 2*j),     0.0)
                    ZG(2*i,     2*j - 1) = zgdif(3, 1) + cmplx(B_STAT(2*i,     2*j - 1), 0.0)
                    ZG(2*i,     2*j)     = zgdif(3, 3) + cmplx(B_STAT(2*i,     2*j),     0.0)
                end if
            end do
        end do
        !$OMP END PARALLEL DO

        ! Reorder columns according to boundary conditions KODE
        nn = 2 * NE
        do j = 1, nn
            if (KODE(j) > 0) then
                do i = 1, nn
                    zch      = ZG(i, j)
                    ZG(i, j) = -ZH(i, j)
                    ZH(i, j) = -zch
                end do
            else
                do i = 1, nn
                    ZG(i, j) = ZG(i, j) * ZGE
                end do
            end if
        end do

        ! Form right-hand side vector {ZDFI} = [ZH]{ZFI}
        do i = 1, nn
            ZDFI(i) = (0.0, 0.0)
            do j = 1, nn
                ZDFI(i) = ZDFI(i) + ZH(i, j) * ZFI(j)
            end do
        end do
    end subroutine HGMATEC

    !-------------------------------------------------------------------
    !> @brief Off-diagonal integration (I /= J) over generator element
    !>        (16 Gauss points) and azimuthal ring (64 Gauss points).
    !-------------------------------------------------------------------
    subroutine EXTIEDC(CXP, CZP, CX1, CZ1, CX2, CZ2, ZH1, ZG1)
        real, intent(in) :: CXP, CZP, CX1, CZ1, CX2, CZ2
        complex, intent(out) :: ZH1(3,3), ZG1(3,3)
        complex :: zu(3,3), zt(3,3)
        real :: xau(3), yau(3), rn(3)
        real :: cax, cxm_loc, caz, czm_loc, sl2, pjacob
        real :: rn3_const, rn_fac, ro, czg, cxg, cyg, ct1, c1, s1
        integer :: ii, jj

        ZH1 = (0.0, 0.0)
        ZG1 = (0.0, 0.0)

        cax     = 0.5 * (CX2 - CX1)
        cxm_loc = 0.5 * (CX1 + CX2)
        caz     = 0.5 * (CZ2 - CZ1)
        czm_loc = 0.5 * (CZ1 + CZ2)

        sl2       = sqrt(cax**2 + caz**2)
        rn3_const = (CX1 - CX2) / (2.0 * sl2)
        rn_fac    = (CZ2 - CZ1) / (2.0 * sl2)

        yau(1) = CXP
        yau(2) = 0.0
        yau(3) = CZP
        pjacob = sl2

        do ii = 1, 16
            ro  = cax * GPG(ii) + cxm_loc
            czg = caz * GPG(ii) + czm_loc
            do jj = 1, 64
                c1 = COSTET64(jj)
                s1 = SINTET64(jj)

                rn(1) = rn_fac * c1
                rn(2) = rn_fac * s1
                rn(3) = rn3_const

                cxg = ro * c1
                cyg = ro * s1
                xau(1) = cxg
                xau(2) = cyg
                xau(3) = czg

                call SF3DDAX(zu, zt, xau, yau, rn)

                ct1 = WTG(ii) * WTT64(jj) * pjacob * SJAC64(jj) * ro

                ZH1(1, 1) = ZH1(1, 1) + (zt(1, 1) * c1 + zt(1, 2) * s1) * ct1
                ZH1(1, 3) = ZH1(1, 3) + zt(1, 3) * ct1
                ZH1(3, 1) = ZH1(3, 1) + (zt(3, 1) * c1 + zt(3, 2) * s1) * ct1
                ZH1(3, 3) = ZH1(3, 3) + zt(3, 3) * ct1

                ZG1(1, 1) = ZG1(1, 1) + (zu(1, 1) * c1 + zu(1, 2) * s1) * ct1
                ZG1(1, 3) = ZG1(1, 3) + zu(1, 3) * ct1
                ZG1(3, 1) = ZG1(3, 1) + (zu(3, 1) * c1 + zu(3, 2) * s1) * ct1
                ZG1(3, 3) = ZG1(3, 3) + zu(3, 3) * ct1
            end do
        end do
    end subroutine EXTIEDC

    !-------------------------------------------------------------------
    !> @brief Evaluates 3D elastodynamic fundamental solutions ZU and ZT.
    !-------------------------------------------------------------------
    subroutine SF3DDAX(ZU, ZT, XAU, YAU, RN)
        complex, intent(out) :: ZU(3,3), ZT(3,3)
        real, intent(in) :: XAU(3), YAU(3), RN(3)
        real :: rc(3), r, r2, inv_r, inv_r2, drn
        complex :: zzp, zzs, zezp, zezs, inv_zzp, inv_zzs, inv_zp2, inv_zs2
        complex :: zfhi, zcappa, zfhidr, zcappadr, zaa, zbb, zcc
        real, parameter :: DELTA(3,3) = reshape( &
            [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], [3, 3])
        integer :: i, j

        r2    = (XAU(1) - YAU(1))**2 + (XAU(2) - YAU(2))**2 + (XAU(3) - YAU(3))**2
        r     = sqrt(r2)
        inv_r = 1.0 / r
        inv_r2 = inv_r * inv_r

        rc(1) = (XAU(1) - YAU(1)) * inv_r
        rc(2) = (XAU(2) - YAU(2)) * inv_r
        rc(3) = (XAU(3) - YAU(3)) * inv_r

        drn = rc(1) * RN(1) + rc(2) * RN(2) + rc(3) * RN(3)

        zzp  = ZKP_C * r
        zzs  = ZKS_C * r
        zezp = exp(zzp)
        zezs = exp(zzs)

        inv_zzp = INV_ZKP_C * inv_r
        inv_zzs = INV_ZKS_C * inv_r
        inv_zp2 = inv_zzp * inv_zzp
        inv_zs2 = inv_zzs * inv_zzs

        zfhi     = (1.0 + inv_zs2 - inv_zzs) * zezs * inv_r &
                 - ZC2_C * (inv_zp2 - inv_zzp) * zezp * inv_r
        zcappa   = (1.0 + 3.0 * inv_zs2 - 3.0 * inv_zzs) * zezs * inv_r &
                 - ZC2_C * (1.0 + 3.0 * inv_zp2 - 3.0 * inv_zzp) * zezp * inv_r
        zfhidr   = (-2.0 + zzs + 3.0 * inv_zzs - 3.0 * inv_zs2) * zezs * inv_r2 &
                 - ZC2_C * (-1.0 + 3.0 * inv_zzp - 3.0 * inv_zp2) * zezp * inv_r2
        zcappadr = (zzs - 4.0 + 9.0 * inv_zzs - 9.0 * inv_zs2) * zezs * inv_r2 &
                 - ZC2_C * (zzp - 4.0 + 9.0 * inv_zzp - 9.0 * inv_zp2) * zezp * inv_r2

        zaa = zfhidr - zcappa * inv_r
        zbb = 4.0 * zcappa * inv_r - 2.0 * zcappadr
        zcc = (ZC1_C - 2.0) * (zaa + 0.5 * zbb - 3.0 * zcappa * inv_r) - 2.0 * zcappa * inv_r

        do i = 1, 3, 2
            do j = 1, 3
                ZU(i, j) = ZC0_C * (zfhi * DELTA(i, j) - zcappa * rc(j) * rc(i))
                ZT(i, j) = FAC_4PI * ((zaa * (drn * DELTA(i, j) + rc(j) * RN(i))) &
                         + rc(i) * rc(j) * drn * zbb + rc(i) * RN(j) * zcc)
            end do
        end do
    end subroutine SF3DDAX

    !-------------------------------------------------------------------
    !> @brief Diagonal singular regularization integration (I == J) of
    !>        the difference (3D Dynamic - 3D Static) over generator
    !>        element (16 Gauss points) and azimuthal ring (128 points).
    !-------------------------------------------------------------------
    subroutine SINGC(CX1, CZ1, CX2, CZ2, ZHDIF, ZGDIF)
        real, intent(in) :: CX1, CZ1, CX2, CZ2
        complex, intent(out) :: ZHDIF(3,3), ZGDIF(3,3)
        complex :: zudif(3,3), ztdif(3,3)
        real :: xai(3), yai(3), rn(3)
        real :: cax, cxm_loc, caz, czm_loc, sl2, pjacob
        real :: rn3_const, rn_fac, ro, czg, cxg, cyg, ct1, c1, s1
        integer :: ii, jj

        ZHDIF = (0.0, 0.0)
        ZGDIF = (0.0, 0.0)

        cax     = 0.5 * (CX2 - CX1)
        cxm_loc = 0.5 * (CX1 + CX2)
        caz     = 0.5 * (CZ2 - CZ1)
        czm_loc = 0.5 * (CZ1 + CZ2)

        sl2       = sqrt(cax**2 + caz**2)
        rn3_const = (CX1 - CX2) / (2.0 * sl2)
        rn_fac    = (CZ2 - CZ1) / (2.0 * sl2)

        yai(1) = cxm_loc
        yai(2) = 0.0
        yai(3) = czm_loc
        pjacob = sl2

        do ii = 1, 16
            ro  = cax * GPG(ii) + cxm_loc
            czg = caz * GPG(ii) + czm_loc
            do jj = 1, 128
                c1 = COSTET128(jj)
                s1 = SINTET128(jj)

                rn(1) = rn_fac * c1
                rn(2) = rn_fac * s1
                rn(3) = rn3_const

                cxg = ro * c1
                cyg = ro * s1
                xai(1) = cxg
                xai(2) = cyg
                xai(3) = czg

                call DIFSF3D(zudif, ztdif, xai, yai, rn)

                ct1 = WTG(ii) * WTT128(jj) * pjacob * SJAC128(jj) * ro

                ZHDIF(1, 1) = ZHDIF(1, 1) + (ztdif(1, 1) * c1 + ztdif(1, 2) * s1) * ct1
                ZHDIF(1, 3) = ZHDIF(1, 3) + ztdif(1, 3) * ct1
                ZHDIF(3, 1) = ZHDIF(3, 1) + (ztdif(3, 1) * c1 + ztdif(3, 2) * s1) * ct1
                ZHDIF(3, 3) = ZHDIF(3, 3) + ztdif(3, 3) * ct1

                ZGDIF(1, 1) = ZGDIF(1, 1) + (zudif(1, 1) * c1 + zudif(1, 2) * s1) * ct1
                ZGDIF(1, 3) = ZGDIF(1, 3) + zudif(1, 3) * ct1
                ZGDIF(3, 1) = ZGDIF(3, 1) + (zudif(3, 1) * c1 + zudif(3, 2) * s1) * ct1
                ZGDIF(3, 3) = ZGDIF(3, 3) + zudif(3, 3) * ct1
            end do
        end do
    end subroutine SINGC

    !-------------------------------------------------------------------
    !> @brief Evaluates regularized difference (3D Dynamic - 3D Static)
    !>        fundamental solutions ZUDIF and ZTDIF.
    !-------------------------------------------------------------------
    subroutine DIFSF3D(ZUDIF, ZTDIF, XAI, YAI, RN)
        complex, intent(out) :: ZUDIF(3,3), ZTDIF(3,3)
        real, intent(in) :: XAI(3), YAI(3), RN(3)
        real :: rc(3), r, r2, inv_r, inv_r2, drn
        complex :: zzp, zzs, zezp, zezs, inv_zzp, inv_zzs, inv_zp2, inv_zs2
        complex :: zfhi, zcappa, zfhidr, zcappadr, zaa, zbb, zcc
        real, parameter :: DELTA(3,3) = reshape( &
            [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], [3, 3])
        integer :: i, j

        r2     = (XAI(1) - YAI(1))**2 + (XAI(2) - YAI(2))**2 + (XAI(3) - YAI(3))**2
        r      = sqrt(r2)
        inv_r  = 1.0 / r
        inv_r2 = inv_r * inv_r

        rc(1) = (XAI(1) - YAI(1)) * inv_r
        rc(2) = (XAI(2) - YAI(2)) * inv_r
        rc(3) = (XAI(3) - YAI(3)) * inv_r

        drn = rc(1) * RN(1) + rc(2) * RN(2) + rc(3) * RN(3)

        zzp  = ZKP_C * r
        zzs  = ZKS_C * r
        zezp = exp(zzp)
        zezs = exp(zzs)

        inv_zzp = INV_ZKP_C * inv_r
        inv_zzs = INV_ZKS_C * inv_r
        inv_zp2 = inv_zzp * inv_zzp
        inv_zs2 = inv_zzs * inv_zzs

        zfhi     = (1.0 + inv_zs2 - inv_zzs) * zezs * inv_r &
                 - ZC2_C * (inv_zp2 - inv_zzp) * zezp * inv_r
        zcappa   = (1.0 + 3.0 * inv_zs2 - 3.0 * inv_zzs) * zezs * inv_r &
                 - ZC2_C * (1.0 + 3.0 * inv_zp2 - 3.0 * inv_zzp) * zezp * inv_r
        zfhidr   = (-2.0 + zzs + 3.0 * inv_zzs - 3.0 * inv_zs2) * zezs * inv_r2 &
                 - ZC2_C * (-1.0 + 3.0 * inv_zzp - 3.0 * inv_zp2) * zezp * inv_r2
        zcappadr = (zzs - 4.0 + 9.0 * inv_zzs - 9.0 * inv_zs2) * zezs * inv_r2 &
                 - ZC2_C * (zzp - 4.0 + 9.0 * inv_zzp - 9.0 * inv_zp2) * zezp * inv_r2

        zaa = zfhidr - zcappa * inv_r
        zbb = 4.0 * zcappa * inv_r - 2.0 * zcappadr
        zcc = (ZC1_C - 2.0) * (zaa + 0.5 * zbb - 3.0 * zcappa * inv_r) - 2.0 * zcappa * inv_r

        do i = 1, 3, 2
            do j = 1, 3
                ZUDIF(i, j) = ZC0_C * (zfhi * DELTA(i, j) - zcappa * rc(j) * rc(i)) &
                            - cmplx((C1_STAT * inv_r) * (C2_STAT * DELTA(i, j) + rc(i) * rc(j)), 0.0)
                ZTDIF(i, j) = FAC_4PI * ((zaa * (drn * DELTA(i, j) + rc(j) * RN(i))) &
                            + rc(i) * rc(j) * drn * zbb + rc(i) * RN(j) * zcc) &
                            - cmplx((C3_STAT * inv_r2) * ((drn * (C4_STAT * DELTA(i, j) &
                            + 3.0 * rc(i) * rc(j))) + (C4_STAT * rc(j) * RN(i) - rc(i) * RN(j))), 0.0)
            end do
        end do
    end subroutine DIFSF3D

    !-------------------------------------------------------------------
    !> @brief Reorders boundary solution vectors {ZFI} (displacements)
    !>        and {ZDFI} (tractions) and computes internal displacements.
    !-------------------------------------------------------------------
    subroutine INTEREC()
        integer :: i, j, k, kk, nn
        complex :: zch
        complex :: zh1(3,3), zg1(3,3)

        nn = 2 * NE
        do i = 1, nn
            if (KODE(i) > 0) then
                zch     = ZFI(i)
                ZFI(i)  = ZDFI(i)
                ZDFI(i) = zch
            else
                ZDFI(i) = ZDFI(i) * ZGE
            end if
        end do

        if (L <= 0) return

        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(k, j, kk, zh1, zg1) SCHEDULE(STATIC)
        do k = 1, L
            ZDSOL(2*k - 1) = (0.0, 0.0)
            ZDSOL(2*k)     = (0.0, 0.0)
            do j = 1, NE
                kk = j + 1
                call EXTIEDC(CXI(k), CZI(k), CX(j), CZ(j), CX(kk), CZ(kk), zh1, zg1)
                ZDSOL(2*k - 1) = ZDSOL(2*k - 1) &
                               + ZDFI(2*j - 1) * zg1(1, 1) + ZDFI(2*j) * zg1(1, 3) &
                               - ZFI(2*j - 1)  * zh1(1, 1) - ZFI(2*j)  * zh1(1, 3)
                ZDSOL(2*k)     = ZDSOL(2*k) &
                               + ZDFI(2*j - 1) * zg1(3, 1) + ZDFI(2*j) * zg1(3, 3) &
                               - ZFI(2*j - 1)  * zh1(3, 1) - ZFI(2*j)  * zh1(3, 3)
            end do
        end do
        !$OMP END PARALLEL DO
    end subroutine INTEREC

    !===================================================================
    ! STATIC AXISYMMETRIC BEM ASSEMBLY (ADAPTED FROM BECKER, 1992)
    !===================================================================

    !-------------------------------------------------------------------
    !> @brief Driver routine to compute static axisymmetric [A_STAT] and
    !>        [B_STAT] matrices once before the frequency loop.
    !-------------------------------------------------------------------
    subroutine ESTAXI()
        call NUMDAT()
        call ASSEMB()
    end subroutine ESTAXI

    !-------------------------------------------------------------------
    !> @brief Computes element Jacobian and outward unit normal (r, z).
    !-------------------------------------------------------------------
    subroutine JACOBI(NODE, NODEE)
        integer, intent(in) :: NODE, NODEE
        real :: ax, ay

        ax = 0.5 * (CX(NODEE) - CX(NODE))
        ay = 0.5 * (CZ(NODEE) - CZ(NODE))
        XJACOB = sqrt(ax**2 + ay**2)

        if (XJACOB < 1.0d-10) then
            write(*, '(/A,I4/A)') ' **** ERRO: O JACOBIANO E ZERO NO NO ', NODE, &
                                   ' *** PROGRAMA NAO EXECUTADO ***'
            stop 'JACOBI : ELEMENTO DE COMPRIMENTO ZERO'
        end if

        XNORM = (CZ(NODEE) - CZ(NODE)) / (2.0 * XJACOB)
        YNORM = (CX(NODE) - CX(NODEE)) / (2.0 * XJACOB)
    end subroutine JACOBI

    !-------------------------------------------------------------------
    !> @brief Initializes elliptic integral polynomial approximations
    !>        and standard/logarithmic Gauss quadrature tables.
    !-------------------------------------------------------------------
    subroutine NUMDAT()
        integer :: i, n

        AA1(1) = 0.096578619622d0
        AA1(2) = 0.031559431627d0
        AA1(3) = 0.023761224857d0
        AA1(4) = 0.025962888452d0
        AA1(5) = 0.0066398011146d0

        BB1(1) = 0.12499929597d0
        BB1(2) = 0.070148757782d0
        BB1(3) = 0.044983875539d0
        BB1(4) = 0.018751660276d0
        BB1(5) = 0.0018472341632d0

        CC1(1) = 0.44315287472d0
        CC1(2) = 0.057566998484d0
        CC1(3) = 0.031761145524d0
        CC1(4) = 0.030662347457d0
        CC1(5) = 0.0076529606032d0

        DD1(1) = 0.24999920273d0
        DD1(2) = 0.093564907830d0
        DD1(3) = 0.054260524448d0
        DD1(4) = 0.021836021169d0
        DD1(5) = 0.0021247918284d0

        if (NGAUSS == 4) then
            XG(1)  = -0.861136311594053d0
            XG(2)  = -0.339981043584856d0
            CG(1)  =  0.347854845137454d0
            CG(2)  =  0.652145154862546d0
            XGL(1) =  0.0414484801993832d0
            XGL(2) =  0.245274914320602d0
            XGL(3) =  0.556165453560276d0
            XGL(4) =  0.848982394532985d0
            CGL(1) =  0.383464068145135d0
            CGL(2) =  0.386875317774762d0
            CGL(3) =  0.190435126950142d0
            CGL(4) =  0.0392254871299598d0
        else if (NGAUSS == 6) then
            XG(1)  = -0.932469514203152d0
            XG(2)  = -0.661209386466264d0
            XG(3)  = -0.238619186083197d0
            CG(1)  =  0.171324492379170d0
            CG(2)  =  0.360761573048139d0
            CG(3)  =  0.467913934572691d0
            XGL(1) =  0.0216340058441169d0
            XGL(2) =  0.1295833911549507d0
            XGL(3) =  0.314020449914766d0
            XGL(4) =  0.538657217351802d0
            XGL(5) =  0.756915337377403d0
            XGL(6) =  0.922668851372120d0
            CGL(1) =  0.238763662578548d0
            CGL(2) =  0.308286573273947d0
            CGL(3) =  0.2453174265632103d0
            CGL(4) =  0.142008756566477d0
            CGL(5) =  0.0554546223248863d0
            CGL(6) =  0.0101689586929323d0
        else if (NGAUSS == 10) then
            XG(1)   = -0.973906528517172d0
            XG(2)   = -0.865063366688985d0
            XG(3)   = -0.679409568299024d0
            XG(4)   = -0.433395394129247d0
            XG(5)   = -0.148874338981631d0
            CG(1)   =  0.066671344308688d0
            CG(2)   =  0.149451349150581d0
            CG(3)   =  0.219086362515982d0
            CG(4)   =  0.269266719309996d0
            CG(5)   =  0.295524224714753d0
            XGL(1)  =  0.00904263096219965063694662745251d0
            XGL(2)  =  0.0539712662225006295042012263704d0
            XGL(3)  =  0.135311824639250774870232111120d0
            XGL(4)  =  0.247052416287159824222545443293d0
            XGL(5)  =  0.380212539609332333972341265091d0
            XGL(6)  =  0.523792317971843201161163824640d0
            XGL(7)  =  0.665775205516424597222381296904d0
            XGL(8)  =  0.794190416011966217358509331891d0
            XGL(9)  =  0.898161091219003538166953162341d0
            XGL(10) =  0.968847988718633539391504526904d0
            CGL(1)  =  0.120955131954570514988582388553d0
            CGL(2)  =  0.186363542564071870327415761808d0
            CGL(3)  =  0.195660873277759982710442500258d0
            CGL(4)  =  0.173577142182906920840382679110d0
            CGL(5)  =  0.135695672995484201669911621386d0
            CGL(6)  =  0.0936467585381105259872906483510d0
            CGL(7)  =  0.0557877273514158740759075889448d0
            CGL(8)  =  0.0271598108992333311459339153986d0
            CGL(9)  =  0.00951518260284851499925482488176d0
            CGL(10) =  0.00163815763359826325487807130901d0
        else if (NGAUSS == 12) then
            XG(1)   = -0.981560634246719d0
            XG(2)   = -0.904117256370475d0
            XG(3)   = -0.769902674194305d0
            XG(4)   = -0.587317954286617d0
            XG(5)   = -0.367831498998180d0
            XG(6)   = -0.125233408511469d0
            CG(1)   =  0.047175336386512d0
            CG(2)   =  0.106939325995318d0
            CG(3)   =  0.160078328543346d0
            CG(4)   =  0.203167426723066d0
            CG(5)   =  0.233492536538355d0
            CG(6)   =  0.249147045813403d0
            XGL(1)  =  0.00654872227908005878925744960907d0
            XGL(2)  =  0.0389468095604499591619910280555d0
            XGL(3)  =  0.0981502631060066288622981979596d0
            XGL(4)  =  0.181138581590631577353463585261d0
            XGL(5)  =  0.283220067667372554704481495110d0
            XGL(6)  =  0.398434435163436643701239367179d0
            XGL(7)  =  0.519952626792352662726661685334d0
            XGL(8)  =  0.640510916716106454303577344168d0
            XGL(9)  =  0.752865012051830578370464647599d0
            XGL(10) =  0.850240024162302200670351679815d0
            XGL(11) =  0.926749683223914101046774595625d0
            XGL(12) =  0.977756129689997479173448469850d0
            CGL(1)  =  0.0931926914439313244913277977276d0
            CGL(2)  =  0.149751827576322364171777231022d0
            CGL(3)  =  0.166557454364593005321875557261d0
            CGL(4)  =  0.159633559436987651160747851380d0
            CGL(5)  =  0.138424831864835621067772292761d0
            CGL(6)  =  0.110016570635721162336976648664d0
            CGL(7)  =  0.0799618217708289702648952525351d0
            CGL(8)  =  0.0524069548246417706500833660994d0
            CGL(9)  =  0.0300710888737611871238229606368d0
            CGL(10) =  0.0142492455879982791070136648695d0
            CGL(11) =  0.00489992458232176093901640845728d0
            CGL(12) =  0.000834029038056903364690968586785d0
        else if (NGAUSS == 16) then
            XG(1)   = -0.9894009d0
            XG(2)   = -0.9445750d0
            XG(3)   = -0.8656312d0
            XG(4)   = -0.7554044d0
            XG(5)   = -0.6178762d0
            XG(6)   = -0.4580168d0
            XG(7)   = -0.2816035d0
            XG(8)   = -0.09501251d0
            CG(1)   =  0.02715246d0
            CG(2)   =  0.06225352d0
            CG(3)   =  0.09515851d0
            CG(4)   =  0.1246290d0
            CG(5)   =  0.1495960d0
            CG(6)   =  0.1691565d0
            CG(7)   =  0.1826034d0
            CG(8)   =  0.1894506d0
            XGL(1)  =  0.00389783448711591592405360527037d0
            XGL(2)  =  0.0230289456168732398203176309848d0
            XGL(3)  =  0.0582803983062404123483532298394d0
            XGL(4)  =  0.108678365091054036487713613051d0
            XGL(5)  =  0.172609454909843937760843776232d0
            XGL(6)  =  0.247937054470578495147671753047d0
            XGL(7)  =  0.332094549129917155984755859320d0
            XGL(8)  =  0.422183910581948600115088366745d0
            XGL(9)  =  0.515082473381462603476277704052d0
            XGL(10) =  0.607556120447728724086384921709d0
            XGL(11) =  0.696375653228214061156318166581d0
            XGL(12) =  0.778432565873265405203868167732d0
            XGL(13) =  0.850850269715391083233822761319d0
            XGL(14) =  0.911086857222271905418818994060d0
            XGL(15) =  0.957025571703542157591520509383d0
            XGL(16) =  0.987047800247984476758697436516d0
            CGL(1)  =  0.0607917100435912328511733871235d0
            CGL(2)  =  0.102915677517582144387691736210d0
            CGL(3)  =  0.122355662046009193557547513197d0
            CGL(4)  =  0.127569246937015988717042209239d0
            CGL(5)  =  0.123013574600070915423123365137d0
            CGL(6)  =  0.111847244855485722621848903429d0
            CGL(7)  =  0.0965963851521243412529681650802d0
            CGL(8)  =  0.0793566643514731387824416770520d0
            CGL(9)  =  0.0618504945819652070951360853113d0
            CGL(10) =  0.0454352465077266686288299526509d0
            CGL(11) =  0.0310989747515818064092528627927d0
            CGL(12) =  0.0194597659273608420780860268669d0
            CGL(13) =  0.0107762549632055256455393162159d0
            CGL(14) =  0.00497254289008764171250524951646d0
            CGL(15) =  0.00167820111005119451503546419059d0
            CGL(16) =  0.000282353764668436321778085987413d0
        end if

        n = 1 + (NGAUSS / 2)
        do i = n, NGAUSS
            XG(i) = -XG(NGAUSS + 1 - i)
            CG(i) =  CG(NGAUSS + 1 - i)
        end do
    end subroutine NUMDAT

    !-------------------------------------------------------------------
    !> @brief Assembles static axisymmetric [A_STAT] and [B_STAT].
    !-------------------------------------------------------------------
    subroutine ASSEMB()
        integer :: i, irow1, irow2, icol1, icol2

        XMU = E / (2.0 * (1.0 + XNU))
        BN1 = 0.0
        BN2 = 0.0

        do NODEP = 1, NNODES
            XP = CXM(NODEP)
            YP = CZM(NODEP)

            A11 = 0.0; A12 = 0.0; A21 = 0.0; A22 = 0.0
            B11 = 0.0; B12 = 0.0; B21 = 0.0; B22 = 0.0

            do IELEMQ = 1, NELEMS
                NODEQ = NODE1(IELEMQ)
                ISELF = 0
                if (NODEP == NODE1(IELEMQ)) ISELF = 1

                if (ISELF == 0) call NONSIN()
                if (ISELF == 1) call SINGU1()
                if (ISELF == 1) call SINGU2()
            end do

            call DIAGAX()

            irow1 = 2 * NODEP - 1
            irow2 = irow1 + 1
            do i = 1, NNODES
                icol1 = 2 * i - 1
                icol2 = icol1 + 1
                A_STAT(irow1, icol1) = A11(i)
                A_STAT(irow1, icol2) = A12(i)
                A_STAT(irow2, icol1) = A21(i)
                A_STAT(irow2, icol2) = A22(i)
                B_STAT(irow1, icol1) = B11(i)
                B_STAT(irow1, icol2) = B12(i)
                B_STAT(irow2, icol1) = B21(i)
                B_STAT(irow2, icol2) = B22(i)
            end do
        end do
    end subroutine ASSEMB

    !-------------------------------------------------------------------
    !> @brief Non-singular static element integration.
    !-------------------------------------------------------------------
    subroutine NONSIN()
        integer :: ig, nodeqe
        real :: aax, aay, xm, ym, facta

        nodeqe = NODEQ + 1
        call JACOBI(NODEQ, nodeqe)

        do ig = 1, NGAUSS
            aax = 0.5 * (CX(NODEQ + 1) - CX(NODEQ))
            aay = 0.5 * (CZ(NODEQ + 1) - CZ(NODEQ))
            xm  = 0.5 * (CX(NODEQ + 1) + CX(NODEQ))
            ym  = 0.5 * (CZ(NODEQ + 1) + CZ(NODEQ))

            XQ = aax * XG(ig) + xm
            YQ = aay * XG(ig) + ym

            call KERAXI()
            facta = 2.0 * PI * XJACOB * CG(ig) * XQ

            A11(NODEQ)  = A11(NODEQ)  + facta * TXX
            A12(NODEQ)  = A12(NODEQ)  + facta * TXY
            A21(NODEQ)  = A21(NODEQ)  + facta * TYX
            A22(NODEQ)  = A22(NODEQ)  + facta * TYY
            B11(IELEMQ) = B11(IELEMQ) + facta * UXX
            B12(IELEMQ) = B12(IELEMQ) + facta * UXY
            B21(IELEMQ) = B21(IELEMQ) + facta * UYX
            B22(IELEMQ) = B22(IELEMQ) + facta * UYY
        end do
    end subroutine NONSIN

    !-------------------------------------------------------------------
    !> @brief Singular static element integration (non-logarithmic part).
    !-------------------------------------------------------------------
    subroutine SINGU1()
        integer :: ig, nodeqe
        real :: aax, aay, xm, ym, fact

        nodeqe = NODEQ + 1
        call JACOBI(NODEQ, nodeqe)

        do ig = 1, NGAUSS
            aax = 0.5 * (CX(NODEQ + 1) - CX(NODEQ))
            aay = 0.5 * (CZ(NODEQ + 1) - CZ(NODEQ))
            xm  = 0.5 * (CX(NODEQ + 1) + CX(NODEQ))
            ym  = 0.5 * (CZ(NODEQ + 1) + CZ(NODEQ))

            XQ  = aax * XG(ig) + xm
            YQ  = aay * XG(ig) + ym
            FN1 = XP - XQ
            FN2 = YP - YQ

            ILOG = 0
            call KERAXI()
            fact = 2.0 * PI * XJACOB * CG(ig) * XQ

            A11(NODEQ)  = A11(NODEQ)  + fact * TXX
            A12(NODEQ)  = A12(NODEQ)  + fact * TXY
            A21(NODEQ)  = A21(NODEQ)  + fact * TYX
            A22(NODEQ)  = A22(NODEQ)  + fact * TYY
            B11(IELEMQ) = B11(IELEMQ) + fact * UXX
            B12(IELEMQ) = B12(IELEMQ) + fact * UXY
            B21(IELEMQ) = B21(IELEMQ) + fact * UYX
            B22(IELEMQ) = B22(IELEMQ) + fact * UYY
        end do
    end subroutine SINGU1

    !-------------------------------------------------------------------
    !> @brief Singular static element integration (logarithmic part).
    !-------------------------------------------------------------------
    subroutine SINGU2()
        integer :: ig, isubel, nodeqe
        real :: factl

        nodeqe = NODEQ + 1
        call JACOBI(NODEQ, nodeqe)

        do ig = 1, NGAUSS
            do isubel = 1, 2
                if (isubel == 1) then
                    XQ = (CX(NODEQ)     - CXM(NODEQ)) * XGL(ig) + CXM(NODEQ)
                    YQ = (CZ(NODEQ)     - CZM(NODEQ)) * XGL(ig) + CZM(NODEQ)
                else
                    XQ = (CX(NODEQ + 1) - CXM(NODEQ)) * XGL(ig) + CXM(NODEQ)
                    YQ = (CZ(NODEQ + 1) - CZM(NODEQ)) * XGL(ig) + CZM(NODEQ)
                end if

                ILOG = 1
                call KERAXI()
                factl = 2.0 * PI * XJACOB * CGL(ig) * XQ

                A11(NODEQ)  = A11(NODEQ)  + factl * TXX
                A12(NODEQ)  = A12(NODEQ)  + factl * TXY
                A21(NODEQ)  = A21(NODEQ)  + factl * TYX
                A22(NODEQ)  = A22(NODEQ)  + factl * TYY
                B11(IELEMQ) = B11(IELEMQ) + factl * UXX
                B12(IELEMQ) = B12(IELEMQ) + factl * UXY
                B21(IELEMQ) = B21(IELEMQ) + factl * UYX
                B22(IELEMQ) = B22(IELEMQ) + factl * UYY
            end do
        end do
    end subroutine SINGU2

    !-------------------------------------------------------------------
    !> @brief Evaluates static axisymmetric displacement and traction
    !>        kernels using complete elliptic integrals.
    !-------------------------------------------------------------------
    subroutine KERAXI()
        real :: xa, xzz, xc, xd, xdc2, xn1, xn2, xn3
        real :: x1, x2, x3, x4, x5, x6, x7, x8
        real :: ua1, ua2, ua3, ua4, xa1, xa2, xa3, xa5, xa6, xa7
        real :: uxxk, uxxe, uxyk, uxye, uyxk, uyxe, uyyk, uyye
        real :: tk1, tk2, tk3, tk4, tk5, tk6, tk7, tk8
        real :: te1, te2, te3, te4, te5, te6, te7, te8
        real :: txxk, txxe, txyk, txye, tyxk, tyxe, tyyk, tyye

        xa   = 1.0 / (16.0 * PI * PI * XMU * (1.0 - XNU))
        xzz  = (YP - YQ)**2
        xc   = sqrt((XP + XQ)**2 + xzz)
        xd   = (XP - XQ)**2 + xzz
        xdc2 = xd * xc * xc
        AM   = 2.0 * sqrt(XP * XQ) / xc

        xn1 = 1.0 - 2.0 * XNU
        xn2 = 2.0 * XNU - 3.0
        xn3 = 3.0 - 4.0 * XNU

        x1 = 2.0 * XP**2 + XQ**2 + 2.0 * xzz
        x2 = 2.0 * XP**2 + 3.0 * xzz
        x3 = XP**2 + XQ**2 + xzz
        x4 = XP**2 - XQ**2 + xzz
        x5 = XQ**2 - XP**2 + xzz
        x6 = 2.0 * XP**2 - 3.0 * XQ**2 + 4.0 * xzz
        x7 = 3.0 * XQ**2 + 2.0 * xzz
        x8 = xzz * x3 * x4 / xdc2

        ua1 = xa / (XP * XQ * xc)
        ua2 = xa * (YP - YQ) / (XP * xc)
        ua3 = xa * (YP - YQ) / (XQ * xc)
        ua4 = 2.0 * xa / xc

        uxxk = ua1 * (xn3 * x3 + xzz)
        uxxe = ua1 * (-xn3 * xc * xc - xzz * x3 / xd)
        uxyk = ua2
        uxye = ua2 * (-x5 / xd)
        uyxk = -ua3
        uyxe = ua3 * x4 / xd
        uyyk = ua4 * xn3
        uyye = ua4 * xzz / xd

        xa1 = xa / (XP * XQ * XQ * xc)
        xa2 = (YP - YQ) * xa / (XP * XQ * xc * xd)
        xa3 = xa / (XP * xc * xd)
        xa5 = (YP - YQ) * xa / (xc * xd)
        xa6 = xa / (XQ * xc * xd)
        xa7 = 2.0 * (YP - YQ) * xa / (xc * xd)

        tk1 = xa1 * (2.0 * XNU * x1 - 1.5 * x2 + 0.5 * x8)
        te1 = (xa1 / xd) * (-2.0 * XNU * (XP * XP * x6 + xzz * x7 + XQ**4) &
            + 3.0 * (XP * XP * x4 + xzz * x1) - 2.0 * x8 * x3)
        tk2 = xa2 * (xn2 * xd + xzz * x3 / (xc * xc))
        te2 = xa2 * (3.0 * xzz - xn2 * x3 - 4.0 * xzz * x3 * x3 / xdc2)
        tk3 = xa3 * (-xn1 * xd + xzz * x5 / (xc * xc))
        te3 = xa3 * (-xzz + xn1 * x5 + 8.0 * xzz * XP * XP * x4 / xdc2)
        tk4 = tk2
        te4 = te2
        tk5 = xa5 * (xd / (XQ * XQ) + 2.0 * xzz / (xc * xc))
        te5 = xa5 * (4.0 * (1.0 + XNU) - x3 / (XQ * XQ) - 8.0 * xzz * x3 / xdc2)
        tk6 = xa6 * (-xn1 * xd - xzz * x4 / (xc * xc))
        te6 = xa6 * (-3.0 * xzz + xn1 * x4 + 4.0 * xzz * x3 * x4 / xdc2)
        tk7 = xa7 * (-xzz / (xc * xc))
        te7 = xa7 * (xn1 + 4.0 * xzz * x3 / xdc2)
        tk8 = tk6
        te8 = te6

        txxk = 2.0 * XMU * (tk1 * XNORM + tk2 * YNORM)
        txxe = 2.0 * XMU * (te1 * XNORM + te2 * YNORM)
        txyk = 2.0 * XMU * (tk3 * YNORM + tk4 * XNORM)
        txye = 2.0 * XMU * (te3 * YNORM + te4 * XNORM)
        tyxk = 2.0 * XMU * (tk5 * XNORM + tk6 * YNORM)
        tyxe = 2.0 * XMU * (te5 * XNORM + te6 * YNORM)
        tyyk = 2.0 * XMU * (tk7 * YNORM + tk8 * XNORM)
        tyye = 2.0 * XMU * (te7 * YNORM + te8 * XNORM)

        if (ISELF == 1 .and. ILOG == 0) then
            S1_LOG = log(xc * xc) - log(FN1 * FN1 + FN2 * FN2)
        end if

        call ELLIPT()

        UXX = uxxk * ELLIPK + uxxe * ELLIPE
        UXY = uxyk * ELLIPK + uxye * ELLIPE
        UYX = uyxk * ELLIPK + uyxe * ELLIPE
        UYY = uyyk * ELLIPK + uyye * ELLIPE
        TXX = txxk * ELLIPK + txxe * ELLIPE
        TXY = txyk * ELLIPK + txye * ELLIPE
        TYX = tyxk * ELLIPK + tyxe * ELLIPE
        TYY = tyyk * ELLIPK + tyye * ELLIPE
    end subroutine KERAXI

    !-------------------------------------------------------------------
    !> @brief Computes complete elliptic integrals K(m) and E(m).
    !-------------------------------------------------------------------
    subroutine ELLIPT()
        integer :: i
        real :: bm, suma1, sumb1, sumc1, sumd1

        bm    = 1.0 - AM * AM
        suma1 = 0.0
        sumb1 = 0.0
        sumc1 = 0.0
        sumd1 = 0.0

        do i = 1, 5
            suma1 = suma1 + AA1(i) * (bm**i)
            sumb1 = sumb1 + BB1(i) * (bm**i)
            sumc1 = sumc1 + CC1(i) * (bm**i)
            sumd1 = sumd1 + DD1(i) * (bm**i)
        end do

        if (ISELF == 0) then
            ELLIPK = log(4.0) + suma1 + log(1.0 / bm) * (0.5 + sumb1)
            ELLIPE = 1.0 + sumc1 + log(1.0 / bm) * sumd1
        else if (ISELF == 1 .and. ILOG == 0) then
            ELLIPK = log(4.0) + suma1 + S1_LOG * (0.5 + sumb1)
            ELLIPE = 1.0 + sumc1 + S1_LOG * sumd1
        else if (ISELF == 1 .and. ILOG == 1) then
            ELLIPK = 1.0 + 2.0 * sumb1
            ELLIPE = 2.0 * sumd1
        end if
    end subroutine ELLIPT

    !-------------------------------------------------------------------
    !> @brief Computes static diagonal terms of [A_STAT] using rigid-body
    !>        axial translation and hydrostatic radial/axial inflation.
    !-------------------------------------------------------------------
    subroutine DIAGAX()
        integer :: node, ielem, nodee
        real :: arz, azz, tr, tz, sum1, sum2, factr, factz, ur, uz, arr, azr

        arz = 0.0
        azz = 0.0
        do node = 1, NNODES
            if (node == NODEP) cycle
            arz = arz - A12(node)
            azz = azz - A22(node)
        end do
        A12(NODEP) = arz
        A22(NODEP) = azz

        do ielem = 1, NELEMS
            node  = NODE1(ielem)
            nodee = node + 1
            call JACOBI(node, nodee)
            tr = XNORM
            tz = 0.0
            BN1(NODEP) = BN1(NODEP) + B11(ielem) * tr + B12(ielem) * tz
            BN2(NODEP) = BN2(NODEP) + B21(ielem) * tr + B22(ielem) * tz
        end do

        sum1  = 0.0
        sum2  = 0.0
        factr = 1.0 - XNU
        factz = -2.0 * XNU

        do node = 1, NNODES
            if (node == NODEP) cycle
            ur   = factr * CXM(node) / E
            uz   = factz * CZM(node) / E
            sum1 = sum1 - A11(node) * ur - A12(node) * uz
            sum2 = sum2 - A21(node) * ur - A22(node) * uz
        end do

        ur  = factr * CXM(NODEP) / E
        uz  = factz * CZM(NODEP) / E
        arr = sum1 + BN1(NODEP) - arz * uz
        azr = sum2 + BN2(NODEP) - azz * uz

        A11(NODEP) = arr / ur
        A21(NODEP) = azr / ur
    end subroutine DIAGAX

end module assembly_mod
