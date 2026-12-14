module bathymetrie 

    use donnees 
    use CL

    implicit none 

    contains 

    subroutine terme_bath(h,x,dx,B,dB)
        real(pr), intent(in) :: h(:), x(:), dx
        real(pr), intent(inout) :: B(:,:)
        real(pr), intent(out) :: dB(:,:)

        integer :: i

        call choose_CL(1,B,x,0.0_pr,0.0_pr) !Pas de valeur privilégier pour t et eps

        do i = 2, size(B,2)-1
            dB(:,i) = -g * h(i)*(1._pr/(2._pr*dx))*(B(:,i+1)-B(:,i-1))
        end do

    end subroutine terme_bath


end module bathymetrie