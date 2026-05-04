program conjugate_gradient_solver
    implicit none

    integer, parameter :: dp = kind(1.0d0)

    integer  :: n, i, iter, max_iter
    real(dp) :: tol, res_norm

    real(dp), allocatable :: A(:,:), b(:), x(:), x_exact(:)

    ! Problem size
    n = 5

    allocate(A(n,n), b(n), x(n), x_exact(n))

    ! Build a symmetric positive definite test matrix (diagonally dominant)
    A = 0.0_dp
    do i = 1, n
        A(i,i) = real(2*n, dp)           ! strong diagonal
        if (i > 1) A(i, i-1) = -1.0_dp
        if (i < n) A(i, i+1) = -1.0_dp
    end do

    ! Exact solution: x_exact = [1, 2, 3, ..., n]
    do i = 1, n
        x_exact(i) = real(i, dp)
    end do

    ! RHS: b = A * x_exact
    b = matmul(A, x_exact)

    ! Solver settings
    x       = 0.0_dp   ! initial guess
    tol     = 1.0d-10
    max_iter = 1000

    write(*,'(A)') '========================================='
    write(*,'(A)') '   Conjugate Gradient Solver (Ax = b)   '
    write(*,'(A)') '========================================='
    write(*,'(A,I4)') '  System size : ', n
    write(*,'(A,ES10.3)') '  Tolerance   : ', tol
    write(*,*)

    call cg_solve(A, b, x, n, tol, max_iter, iter, res_norm)

    ! Report results
    write(*,'(A,I6)')    '  Iterations  : ', iter
    write(*,'(A,ES12.4)') '  Final |r|/|b|: ', res_norm
    write(*,*)
    write(*,'(A)') '  Solution comparison:'
    write(*,'(3X,A6,2A14)') 'Index', 'Computed', 'Exact'
    write(*,'(3X,A6,2A14)') '-----', '--------', '-----'
    do i = 1, n
        write(*,'(3X,I6,2F14.8)') i, x(i), x_exact(i)
    end do

    write(*,*)
    write(*,'(A,ES12.4)') '  Max |error| : ', maxval(abs(x - x_exact))

    deallocate(A, b, x, x_exact)

end program conjugate_gradient_solver


! ------------------------------------------------------------------
! Conjugate Gradient solver for SPD systems: A x = b
!
! Arguments:
!   A        - (n x n) symmetric positive definite matrix
!   b        - (n)     right-hand side vector
!   x        - (n)     initial guess on entry, solution on exit
!   n        - system size
!   tol      - relative residual tolerance  ||r|| / ||b|| < tol
!   max_iter - maximum number of iterations
!   iter     - iterations performed (output)
!   res_norm - final relative residual norm (output)
! ------------------------------------------------------------------
subroutine cg_solve(A, b, x, n, tol, max_iter, iter, res_norm)
    implicit none
    integer, parameter :: dp = kind(1.0d0)

    integer,  intent(in)    :: n, max_iter
    real(dp), intent(in)    :: A(n,n), b(n), tol
    real(dp), intent(inout) :: x(n)
    integer,  intent(out)   :: iter
    real(dp), intent(out)   :: res_norm

    real(dp) :: r(n), p(n), Ap(n)
    real(dp) :: alpha, beta, rr_old, rr_new, b_norm

    b_norm = dot_product(b, b)
    if (b_norm == 0.0_dp) b_norm = 1.0_dp
    b_norm = sqrt(b_norm)

    ! r = b - A*x
    r = b - matmul(A, x)
    p = r
    rr_old = dot_product(r, r)

    iter = 0

    do while (sqrt(rr_old) / b_norm > tol .and. iter < max_iter)
        Ap    = matmul(A, p)
        alpha = rr_old / dot_product(p, Ap)

        x      = x + alpha * p
        r      = r - alpha * Ap
        rr_new = dot_product(r, r)

        beta  = rr_new / rr_old
        p     = r + beta * p

        rr_old = rr_new
        iter   = iter + 1
    end do

    res_norm = sqrt(rr_old) / b_norm

end subroutine cg_solve
