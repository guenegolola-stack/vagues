module donnees 

    implicit none 

    !! DECLARATION DES CSTES

    integer, parameter                                     :: pr=8
    real(pr), parameter                                    :: g=9.81_pr

    !! DECLARATION DES VARIABLES     
    real(pr), dimension(:), allocatable                    :: q
    real(pr) :: u 

    real(pr), parameter :: pi = 4.0_pr*atan(1.0_pr)

    real(PR), parameter :: Domain_Length = 1._PR
    real(PR), parameter :: Tmax = 0.05_pr
    integer :: N

end module donnees 