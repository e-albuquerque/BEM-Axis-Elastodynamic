!-----------------------------------------------------------------------
! MODULE: solver_mod
!> @brief Linear system solver wrapper using LAPACK ZGESV for complex
!>        double-precision boundary element equations.
!-----------------------------------------------------------------------
module solver_mod
    implicit none

contains

    !-------------------------------------------------------------------
    !> @brief Solves the complex linear system [ZA]{ZB} = {RHS} in-place
    !>        using LAPACK's LU decomposition with partial pivoting (ZGESV).
    !-------------------------------------------------------------------
    subroutine SLNPD(ZA, ZB, N)
        integer, intent(in) :: N
        complex, intent(inout) :: ZA(N, N), ZB(N)
        integer, allocatable :: IPIV(:)
        integer :: INFO

        allocate(IPIV(N))
        call ZGESV(N, 1, ZA, N, IPIV, ZB, N, INFO)
        if (INFO /= 0) then
            write(*, '(A,I5)') ' **** ERRO ZGESV: SINGULARIDADE OU FALHA NA LINHA ', INFO
            stop 'SLNPD : SISTEMA SINGULAR'
        end if
        deallocate(IPIV)
    end subroutine SLNPD

end module solver_mod
