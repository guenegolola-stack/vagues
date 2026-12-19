program main

    use donnees
    use Sol_analytiques
    use Sol_numeriques
    use CL

    implicit none 

    real(pr), dimension(:,:), allocatable :: w, Wexact, W_an, Source, Term_Bath, Term_Flux
    real(pr), dimension(:), allocatable   :: x, X_an, Bath, Surf_libre
    real(pr) ::  t, dx, L, errL2, dt, eps, cfl, dt_cfl

    integer :: i, out_n, raffinement
    
    pause = .TRUE.
    dx=0.005_pr
    L=1.0_pr
    N=int(L/dx)
    eps = 1.e-2_pr
    cfl = 0.9_pr

    allocate(W(2,N+2), x(N+2), X_an(N+2), Term_Flux(2,N+2), Surf_libre(N+2), Wexact(2,N+2), W_an(2,N+2))
    allocate(Source(2,N+2), Bath(N+2), Term_Bath(2,N+2))
    
    Fout = Tmax * 1.e-1

    Wexact = 0._PR

    t = 0._PR
    Tout = Fout

    out_n = 0

! ================================
! CAS RIEMANN 
! ================================

    do i = 1,N+2
        X_an(i) = (real(i-1,PR)-0.5_PR)*dx
        x(i) = (real(i-1,PR)-0.5_PR)*dx
    end do
    
    W_an(:,1)   = (/ 1._PR, 0._PR /)
    W_an(:,N+2) = (/ 0.5_PR, 0._PR /)

    do i = 2,N/2+1
        W(:,i) = (/1._PR,0._PR/)
    end do

    do i = N/2+2,N+1
        W(:,i) = (/0.5_PR,0._PR/)
    end do


! ===========================================================
!    SOLUTION MANUFACTUREE POUR CALCUL D'ORDRE    
! ===========================================================

    ! do i = 1, N+2
    !     X_an(i) = (real(i-1,PR))*dx
    !     x(i) = (real(i-1,PR))*dx
    ! end do

    ! open(unit=20,file="convergence.dat",status="replace")
    ! do raffinement = 1,8

    !     dx = 0.02_pr/(2.0_pr**(raffinement-1))
    !     N  = int(L/dx)

    !     if (allocated(W)) deallocate(W,x,X_an,Wexact,W_an,Source,Term_Flux)

    !     allocate(W(2,N+2),x(N+2),X_an(N+2), Term_Flux(2,N+2),Wexact(2,N+2),W_an(2,N+2), Source(2,N+2))

    !     do i = 1, N+2
    !         X_an(i) = (real(i-1,PR))*dx
    !         x(i) = (real(i-1,PR))*dx
    !     end do

    !     call Verif_sol_manufact(X_an,0._pr,Wexact,eps)
        
    !     do i=1,N+2
    !         W(1,i)=Wexact(1,i)
    !         W(2,i)=Wexact(2,i)
    !     end do

    !     call choose_CL(2,W,x,0.0_pr,eps)

    !     t = 0._pr

    !     do while (t < Tmax)

    !         call calc_dt(W,dx,dt,cfl)

    !         if (t+dt > Tmax) dt = Tmax-t

    !         call Terme_Source_Sol_Manufacturee(x,t,Source,eps)
    !         call VF(W,Term_Flux)
    !           W= Euler(w,Term_Flux, dx, dt)
    !         W = W +dt*Source
    !         call choose_CL(2,W,x,t+dt,eps)

    !         t = t + dt

    !     end do

    !     Solution exacte au temps final

    !     call Verif_sol_manufact(X_an,Tmax,Wexact,eps)

    !     call convergence(dx,Wexact,W,errL2)

    !     write(20,*) dx, errL2

    ! end do
    ! close(20)

! =============================
! TEST BATHYMETRIE 
! =============================

    ! do i=1,N+2
    !     x(i) = (i-1)*dx
    ! end do

    ! do i=1,N+2

    !     Bath(i) = 0.2_pr*exp(-100._pr*(x(i)-0.5_pr)**2)

    !     Surf_libre(i) = 1._pr

    !     W(1,i) = Surf_libre(i) - Bath(i)

    !     W(2,i) = 0._pr

    ! end do

    ! Bath(1) = Bath(2)
    ! Bath(N+2) = Bath(N+1)

    ! Term_Bath = 0._pr 
    ! do i=2,N+1
    !     Term_Bath(2,i) = -g*W(1,i) *(Bath(i+1)-Bath(i-1)) /(2._pr*dx)
    ! end do

   
    ! do while (t<tmax) 
    !     call calc_dt(w,dx,dt_cfl,cfl)
    !     call choose_CL(1,w,x,0.0_pr,0.0_pr)
    !     Term_Bath = 0._pr 
    !     do i=2,N+1
    !         Term_Bath(2,i) = -g*W(1,i) *(Bath(i+1)-Bath(i-1)) /(2._pr*dx)
    !     end do
        ! call VF(W,Term_Flux)
        ! dt= min(dt_cfl,Tmax-t)
        ! W= Euler(w,Term_Flux, dx, dt)
    !     W = W + dt*Term_Bath
    !     t=t+dt
    ! end do 

    ! do i =1, N+2
    !     Surf_libre(i) = Bath(i) + W(1,i)
    ! end do



! ==========================================
! VERIFIER COURBES NUMERIQUES ET EXACTES 
! ==========================================

    do while (t<tmax) 
        call calc_dt(W,dx,dt_cfl,cfl)
        call choose_CL(1,w,x,0.0_pr,0.0_pr)
        call VF(W,Term_Flux)
        dt= min(dt_cfl,Tmax-t)
        W= Euler(w,Term_Flux, dx, dt)
        t=t+dt
    end do 

    call Riemann(X_an-0.5_PR, W_an(:,1), W_an(:,N+2), t, Wexact)

    open(unit=11,file="sol_exacte.dat",action="write")
    do i=1,N+2
        write(11,*) X_an(i), Wexact(1,i), Wexact(2,i)
    end do

    close(11)

    open(unit=10, file="sol_num.dat", action="write")
    do i = 2,N+1
        write(10,*) x(i), w(1,i), w(2,i)
    end do
    close(10)


    ! call Riemann(X_an-0.5_PR, W_an(:,1), W_an(:,N+2), t, Wexact)
    ! call Save_Solution_an(X_an,B,Wexact,t,out_n)

    ! t=0.0_pr

    ! do while (t < Tmax)
    !     dt = min(Tmax-t,Tout-t)
    !     t = t + dt

    !     call Riemann(X_an-0.5_PR, W_an(:,1), W_an(:,N+2), t, Wexact)

    !     if (abs(t-Tout) < 1.d-12 .OR. abs(t-Tmax) < 1.d-12 .OR. Fout <= 0._PR) then
    !         if (Fout > 0._PR) then
    !             Tout = Tout + Fout
    !         end if
    !         out_n = out_n + 1
    !         call Save_Solution_an(X_an,B,Wexact,t,out_n)

    !     end if
    ! end do


    deallocate(W, Term_Flux, Bath, Term_Bath,x, x_an, Wexact, W_an, Source)

end program main 