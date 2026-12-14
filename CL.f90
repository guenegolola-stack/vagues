module CL 

    use donnees 

    implicit none 

    contains

    subroutine choose_CL(type_cl,W,x,t,eps)
        integer, intent(in) :: type_cl
        real(pr), intent(in) :: x(:), t, eps
        real(pr), intent(inout) :: W(:,:)
        

        if (type_cl == 1) then                     !! Cas CL "lissées"

            W(:,1) = W(:,2)
            W(:,size(W,2)) = W(:,size(W,2)-1)

        else if (type_cl == 2) then                !! Cas CL spécifique au choix de la solution manufacturee

            W(1,1) = 1._pr + eps*exp(x(1)+t)
            W(2,1) = eps*exp(x(1)+t)

            W(1,size(W,2)) = 1._pr + eps*exp(x(size(x))+t)
            W(2,size(W,2)) = eps*exp(x(size(x))+t)

        end if 

    end subroutine choose_CL



end module CL