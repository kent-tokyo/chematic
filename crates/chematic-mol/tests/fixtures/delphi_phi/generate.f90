! Generate the five-record DelPhi v4 profile with gfortran.
program fixture
  implicit none
  integer :: i, j, k, u
  real(kind=4) :: phi(3,3,3), scale, center(3)
  character(len=20) :: upper
  character(len=10) :: next
  character(len=60) :: title
  character(len=16) :: bottom
  character(len=256) :: path
  call get_command_argument(1, path)
  upper = 'fixture header'
  next = 'potential'
  title = 'Fortran independent fixture'
  bottom = 'end map'
  scale = 2.0
  center = [10., 20., 30.]
  do k=1,3
    do j=1,3
      do i=1,3
        phi(i,j,k) = 100*i + 10*j + k
      end do
    end do
  end do
  open(newunit=u, file=trim(path), form='unformatted', status='replace')
  write(u) upper
  write(u) next, title
  write(u) phi
  write(u) bottom
  write(u) scale, center
  close(u)
end program fixture
