module Sol_numeriques 

    use donnees 
    use CL

    implicit none 

    contains 

    function Flux(w) result(F)
        real(pr), dimension(:), intent(in) :: W
        real(pr), dimension(2)             :: F

        F(1)= W(2)
        F(2)= (W(2)**2)/W(1) + (g/2._pr)*W(1)**2

    end function Flux

    function vp_Flux(w) result(vp)
        real(pr), dimension(:), intent(in)  :: w
        real(pr) :: W1, W2
        real(pr), dimension(2) :: vp

        W1= W(2)/W(1) -(g*W(1))**(1/2._pr)
        W2= W(2)/W(1) + (g*W(1))**(1/2._pr)

        vp(1)=W1
        vp(2)=W2

    end function vp_flux

    subroutine eigenvalue(vp,vp_min,vp_max)

        real(pr), intent(in) :: vp(2)
        real(pr), intent(out) :: vp_min,vp_max

        vp_min = minval(vp)
        vp_max = maxval(vp)

    end subroutine eigenvalue

    function Flux_HLL(WL,WR) result(F)
        real(pr), dimension(2) :: F, F_temp_R, F_temp_L, vp_min, vp_max
        real(pr), dimension(2), intent(in) :: WL, WR 
        real(pr) :: vp_R_min, vp_R_max, vp_L_min, vp_L_max
        real(pr) :: vpL,vpR 

        call eigenvalue(vp_Flux(WL), vp_L_min, vp_L_max)
        call eigenvalue(vp_Flux(WR), vp_R_min, vp_R_max)

        vp_min(1)= vp_L_min
        vp_min(2)= vp_R_min

        vp_max(1)= vp_L_max
        vp_max(2)= vp_R_max

        vpL = minval(vp_min)
        vpR = maxval(vp_max)

        F_temp_L = Flux(WL)
        F_temp_R = Flux(WR)

        if (vpL >= 0._pr) then
            F = F_temp_L
        else if (vpR <= 0._pr) then
            F = F_temp_R
        else
            F(1) = (vpR*F_temp_L(1) - vpL*F_temp_R(1) + vpR*vpL*(WR(1)-WL(1))) / (vpR - vpL)
            F(2) = (vpR*F_temp_L(2) - vpL*F_temp_R(2) + vpR*vpL*(WR(2)-WL(2))) / (vpR - vpL)
        end if
            
    end function Flux_HLL

    subroutine calc_dt(W,dx,dt,cfl)
        real(pr), dimension(:,:), intent(in) :: W
        real(pr), intent(in) :: dx, cfl
        real(pr), intent(out) :: dt
        integer :: i 
        real(pr), dimension(size(w,2)) :: vp_min, vp_max, vp

        vp = 0._pr

        do i = 2,size(w,2)-1
            call eigenvalue(vp_Flux(w(:,i)), vp_min(i), vp_max(i))

            if (abs(vp_max(i)) < abs(vp_min(i))) then
                vp(i)=abs(vp_min(i))
            else
                vp(i)=abs(vp_max(i))
            end if
        end do

        dt = cfl*dx/(2._pr*maxval(vp))

    end subroutine calc_dt


    subroutine VF(w,S)
        real(pr), dimension(:,:), intent(in) :: w
        real(pr), intent(out) :: S(:,:)
        real(pr), dimension(size(w,1)) :: fg, fd
        integer :: i

        S = 0._pr

        do i = 2, size(w,2)-1
            fg = Flux_HLL(W(:,i-1),W(:,i))
            fd = Flux_HLL(W(:,i),W(:,i+1))

            S(:,i) = fd - fg
        end do

    end subroutine VF

    function Euler(w,S,dx,dt) result(Wn1)

        real(pr), dimension(:,:), intent(in) :: w,S
        real(pr), intent(in) :: dx, dt
        real(pr), dimension(size(w,1),size(w,2)) :: Wn1

        Wn1 = W

        Wn1(:,2:size(W,2)-1) = W(:,2:size(W,2)-1) - (dt/dx)*S(:,2:size(W,2)-1)

    end function Euler


    !!! RELATIF A LA SOLUTION MANUFACTUREE !!!

    subroutine Terme_Source_Sol_Manufacturee(x,t,S,eps)
        real(pr), intent(in) :: t, x(:), eps
        real(pr), dimension(:,:), intent(out) :: S

        S(1,:) = 2._pr*eps*exp(x(:)+t)
        S(2,:) = eps*exp(x(:)+t) + (g/2._pr)*(2._pr*eps*exp(x(:)+t)+2._pr*exp(2._pr*(x(:)+t))*eps**2) &
                + (2._pr*exp(2._pr*(x(:)+t))*eps**2 + exp(3._pr*(x(:)+t))*eps**3)/((1._pr+eps*exp(x(:)+t))**2)

    end subroutine Terme_Source_Sol_Manufacturee


    subroutine convergence(dx,Sol_an,Sol_num,errL2)

        real(pr), intent(in) :: dx
        real(pr), intent(in) :: Sol_an(:,:), Sol_num(:,:)
        real(pr), intent(out) :: errL2

        integer :: i

        errL2 = 0._pr

        do i = 2,size(Sol_num,2)-1
            errL2 = errL2 + (Sol_num(1,i)-Sol_an(1,i))**2
        end do

        errL2 = sqrt(dx*errL2)

    end subroutine convergence


end module Sol_numeriques