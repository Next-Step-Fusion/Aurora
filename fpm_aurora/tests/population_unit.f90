! Unit test of aurora_population (../src/aurora_population.f90), run by test_lib_population.py:
! validate_input_population (per-node tolerance, external input) and
! accept_solver_population (array-wide tolerance, result of a trial step).
program test_population
  use aurora_population, only: validate_input_population, accept_solver_population
  implicit none
  integer, parameter :: nr=6, nz=4
  real(8) :: a(nr,nz), b(nr,nz), c(nr,nz), tol, s, before
  logical :: ok
  integer :: fails, i

  fails=0
  call base(a)
  s=maxval(abs(a)); tol=128.d0*epsilon(1.d0)*s

  ! --- both: no negatives, unchanged
  b=a; ok=validate_input_population(b); call check('input: no negatives, unchanged', ok .and. all(b==a))
  b=a; ok=accept_solver_population(b); call check('solver: no negatives, unchanged', ok .and. all(b==a))

  ! --- both: roundoff in a full node, node total kept, other nodes unchanged
  b=a; b(2,1)=-1.d-8; before=sum(b(2,:))
  ok=validate_input_population(b)
  call check('input: roundoff in full node accepted', ok .and. all(b>=0.d0))
  call check('  node total kept', abs(sum(b(2,:))-before) <= 4*epsilon(1.d0)*sum(a(2,:)))
  call check('  other nodes unchanged', all(b([1,3,4,5,6],:)==a([1,3,4,5,6],:)))
  b=a; b(2,1)=-1.d-8; ok=accept_solver_population(b)
  call check('solver: roundoff in full node accepted', ok .and. abs(sum(b(2,:))-before) <= 4*epsilon(1.d0)*sum(a(2,:)))

  ! --- both: real undershoot (1e-5 of the peak) rejected, array untouched
  b=a; b(3,2)=-1.d-5*s; c=b
  ok=validate_input_population(b); call check('input: undershoot rejected, untouched', .not.ok .and. all(b==c))
  ok=accept_solver_population(b); call check('solver: undershoot rejected, untouched', .not.ok .and. all(b==c))

  ! --- the reported case: peak 1e12 elsewhere, sparse node [0.001, -0.002, 0, 0]
  b=a*(1.d12/s); b(5,:)=[1.d-3,-2.d-3,0.d0,0.d0]; c=b
  ok=validate_input_population(b); call check('input: sparse node [1e-3,-2e-3,0] rejected, untouched', .not.ok .and. all(b==c))
  ok=accept_solver_population(b)
  call check('solver: same node accepted and zeroed (below 128*eps*1e12)', ok .and. all(b(5,:)==0.d0))
  call check('  other nodes unchanged', all(b([1,2,3,4,6],:)==c([1,2,3,4,6],:)))

  ! --- empty node with -1e-30 (1e-40 of the peak)
  b=a; b(5,:)=0.d0; b(5,3)=-1.d-30; c=b
  ok=validate_input_population(b); call check('input: empty node -1e-30 rejected', .not.ok .and. all(b==c))
  ok=accept_solver_population(b); call check('solver: empty node -1e-30 accepted, zeroed', ok .and. all(b(5,:)==0.d0))

  ! --- nearly empty node: max 1e-20, value -1e-30
  b=a; b(5,:)=0.d0; b(5,1)=1.d-20; b(5,2)=-1.d-30; c=b
  ok=validate_input_population(b); call check('input: node 1e-20 with -1e-30 rejected', .not.ok .and. all(b==c))
  ok=accept_solver_population(b)
  call check('solver: node 1e-20 with -1e-30 accepted, total kept', ok .and. all(b(5,:)>=0.d0) .and. &
       abs(sum(b(5,:))-(1.d-20-1.d-30)) <= 4*epsilon(1.d0)*1.d-20)

  ! --- per-node tolerance edge for input, array-wide edge for solver
  b=a; b(4,4)=-0.5d0*128.d0*epsilon(1.d0)*maxval(a(4,:))
  call check('input: -tol_node/2 accepted', validate_input_population(b))
  b=a; b(4,4)=-2.d0*128.d0*epsilon(1.d0)*maxval(a(4,:))
  call check('input: -2 tol_node rejected', .not.validate_input_population(b))
  b=a; b(4,4)=-0.5d0*tol
  call check('solver: -tol/2 accepted', accept_solver_population(b))
  b=a; b(4,4)=-2.d0*tol
  call check('solver: -2 tol rejected', .not.accept_solver_population(b))

  ! --- non-finite rejected by both
  b=a; b(1,1)=huge(1.d0); b(1,1)=b(1,1)*10.d0
  call check('input: infinity rejected', .not.validate_input_population(b))
  call check('solver: infinity rejected', .not.accept_solver_population(b))

  ! --- denormal-scale array: solver floor tiny/eps; input stays per node
  b=0.d0; b(1,1)=1.d-310; b(2,2)=-1.d-311
  ok=accept_solver_population(b); call check('solver: denormal-scale array accepted', ok .and. all(b>=0.d0))

  ! --- scale invariance of rejection
  do i=1,2
     b=a*merge(1.d-280,1.d0,i==1); b(3,2)=-1.d-5*maxval(abs(b)); c=b
     call check('input: scale-invariant rejection', .not.validate_input_population(b))
     call check('solver: scale-invariant rejection', .not.accept_solver_population(c))
  enddo

  if(fails==0) then
     print *, 'PASS aurora_population'
  else
     print *, 'FAIL aurora_population:', fails
     stop 1
  endif
contains
  subroutine base(x)
    real(8), intent(out) :: x(nr,nz)
    integer :: i, j
    do i=1,nr
       do j=1,nz
          x(i,j)=1.d10/dble(i*j)
       enddo
    enddo
  end subroutine
  subroutine check(name, cond)
    character(*), intent(in) :: name
    logical, intent(in) :: cond
    if(cond) then
       print '(a,a)', 'ok    ', name
    else
       print '(a,a)', 'FAIL  ', name
       fails=fails+1
    endif
  end subroutine
end program test_population
