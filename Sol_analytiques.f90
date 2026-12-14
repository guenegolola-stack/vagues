module Sol_analytiques

    use donnees
    
    implicit none

    real(PR) :: Tout, Fout

    logical :: pause

    contains

    subroutine Verif_sol_manufact(Xloc,t,W,eps)

        real(pr), intent(in) :: Xloc(:), t
        real(pr), intent(out) :: W(2,size(Xloc))

        real(pr), intent(in) :: eps

        integer :: i

        do i=1,size(Xloc)

            W(1,i)=1._pr + eps*exp(Xloc(i)+t)

            W(2,i)= eps*exp(Xloc(i)+t)

        end do

    end subroutine Verif_sol_manufact

    subroutine Riemann(Xloc, WL, WR, temps, Wsol)

        implicit none

        real(PR), intent(in) :: Xloc(:), WL(2), WR(2), temps
        real(PR), intent(out) :: Wsol(2,size(Xloc))

        real(PR) :: HL, HR, UL, UR, CL, CR
        real(PR) :: Hstar, Ustar, Cstar
        real(PR) :: xi, a, b, m, F
        real(PR) :: fL, fR, SL, SR
        real(PR) :: headL, tailL, headR, tailR
        real(PR) :: h, u
        integer :: i, iter

        HL = WL(1)
        HR = WR(1)

        UL = WL(2)/HL
        UR = WR(2)/HR

        CL = sqrt(g*HL)
        CR = sqrt(g*HR)

        if (temps <= 0._PR) then
            do i = 1,size(Xloc)
                if (Xloc(i) < 0._PR) then
                    Wsol(:,i) = WL
                else
                    Wsol(:,i) = WR
                end if
            end do
            return
        end if

        a = 0._PR
        b = max(HL,HR)

        do while (wave(b,HL) + wave(b,HR) + UR - UL < 0._PR)
            b = 2._PR*b
        end do

        do iter = 1,100

            m = 0.5_PR*(a+b)
            F = wave(m,HL) + wave(m,HR) + UR - UL
            if (F > 0._PR) then
                b = m
            else
                a = m
            end if
        end do

        Hstar = 0.5_PR*(a+b)

        fL = wave(Hstar,HL)
        fR = wave(Hstar,HR)

        Ustar = 0.5_PR*(UL+UR+fR-fL)
        Cstar = sqrt(g*Hstar)

        if (Hstar > HL) then
            SL = UL - sqrt(g*Hstar*(Hstar+HL)/(2._PR*HL))
        else
            headL = UL-CL
            tailL = Ustar-Cstar
        end if

        if (Hstar > HR) then
            SR = UR + sqrt(g*Hstar*(Hstar+HR)/(2._PR*HR))
        else
            headR = UR+CR
            tailR = Ustar+Cstar
        end if

        do i = 1,size(Xloc)

            xi = Xloc(i)/temps

            if (Hstar > HL) then
                if (xi < SL) then
                    h = HL
                    u = UL
                    Wsol(:,i) = (/ h, h*u /)
                    cycle
                end if

            else

                if (xi < headL) then
                    h = HL
                    u = UL
                    Wsol(:,i) = (/ h, h*u /)
                    cycle

                else if (xi < tailL) then
                    h = ((UL+2._PR*CL-xi)/3._PR)**2/g
                    u = (UL+2._PR*CL+2._PR*xi)/3._PR
                    Wsol(:,i) = (/ h, h*u /)
                    cycle
                end if
            end if


            if (Hstar > HR) then

                if (xi > SR) then
                    h = HR
                    u = UR
                    Wsol(:,i) = (/ h, h*u /)
                    cycle
                end if
            else
                if (xi > headR) then
                    h = HR
                    u = UR
                    Wsol(:,i) = (/ h, h*u /)
                    cycle

                else if (xi > tailR) then
                    h = ((xi-UR+2._PR*CR)/3._PR)**2/g
                    u = (2._PR*xi+UR-2._PR*CR)/3._PR
                    Wsol(:,i) = (/ h, h*u /)
                    cycle
                end if
            end if
            h = Hstar
            u = Ustar
            Wsol(:,i) = (/ h, h*u /)

        end do
    end subroutine Riemann


    function wave(h,hk) result(val)

        real(PR), intent(in) :: h, hk
        real(PR) :: val

        if (h > hk) then
            val = (h-hk)*sqrt(g*0.5_PR*(1._PR/h+1._PR/hk))
        else
            val = 2._PR*(sqrt(g*h)-sqrt(g*hk))
        end if

    end function wave


    subroutine Save_Solution_an(Xloc, Bloc, Wloc, temps, number)

        real(PR), intent(in) :: Xloc(:), Bloc(:)
        real(PR), intent(in) :: Wloc(:,:)
        real(PR), intent(in) :: temps

        integer, intent(in) :: number
        integer :: i, unit
        character(len=50) :: filename

        write(filename,'("solution_EX",I4.4,".dat")') number

        open(newunit=unit,file=trim(filename),status='replace')

        write(unit,*) 'Temps = ', temps
        write(unit,*) 'X B Surface Velocity'

        do i = 1,size(Xloc)

            if (abs(Wloc(1,i)) > 1.e-12_PR) then
                write(unit,'(4ES20.10)') Xloc(i), Bloc(i), Bloc(i)+Wloc(1,i), Wloc(2,i)/Wloc(1,i)
            else
                write(unit,'(4ES20.10)') Xloc(i), Bloc(i), Bloc(i)+Wloc(1,i), 0._PR
            end if
        end do
        close(unit)

    end subroutine Save_Solution_an

end module Sol_analytiques