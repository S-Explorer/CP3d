module Prtcl_Integration
#ifdef MTSA
  use mpi
  use m_Decomp2d,only:nrank,real_type
  use m_Parameters,only:xlx,yly,zlz
#endif
  use m_TypeDef
  use Prtcl_Property
  use Prtcl_Variables
  use Prtcl_Parameters
  use m_Parameters,only:gravity,PrGradData,IsUxConst,SimTime
  implicit none
  private
  real(RK),parameter,dimension(2):: AB2C = [1.5_RK,-0.5_RK]
  real(RK),parameter,dimension(3):: AB3C = [23.0_RK,-16.0_RK,5.0_RK]/12.0_RK
  
  public::Prtcl_Integrate
#ifdef MTSA
  public::MTSA_InitBenchmark,MTSA_TraceBenchmark,MTSA_ResumeTrace
  logical::benchmarkReleased=.false.
  character(*),parameter:: TraceHeader = &
    '# time x y z r vx vy vz wx wy wz contact_x contact_y contact_z hydro_x hydro_y hydro_z released'
#endif
#ifdef ObliqueWallTest
  logical::IsRotate=.false.
#endif
contains

  !******************************************************************
  ! Prtcl_Integrate
  !******************************************************************
  subroutine Prtcl_Integrate(iCountACM)
    implicit none
    integer,intent(in)::iCountACM
    
    ! locals
    integer::pid,itype
    type(real3)::linVel1,rotVel1,FpLinAcc,FpRotAcc,GravityToTal
    real(RK)::dt,dth,MassEff,InertiaEff,MassInFluid,TimeIntCoe(2)
#ifdef ObliqueWallTest
    real(RK)::rMagnitude,rxDir,ryDir
#endif
#ifdef MTSA
    logical::prescribeVelocity
    real(RK)::prescribedY

    TimeIntCoe=[1.0_RK,0.0_RK]
    prescribeVelocity=.false.
    prescribedY=0.0_RK
    if(CollisionTest/=0 .and. .not.DryBenchmark) call MTSA_BenchmarkVelocity(prescribeVelocity,prescribedY)
#else
    if(iCountACM==1) then
      TimeIntCoe(1)=1.0_RK
      TimeIntCoe(2)=0.0_RK
    else
      TimeIntCoe(1)=AB2C(1)
      TimeIntCoe(2)=AB2C(2)
    endif
#endif
    GravityToTal=DEM_Opt%Gravity
    if(IsAddFluidPressureGradient .and. IsUxConst) GravityToTal%x= PrGradData(2)
    
    dt=DEM_opt%dt;   dth=dt*0.5_RK
    DO pid =1,GPrtcl_list%nlocal
      itype  = GPrtcl_pType(pid)
      InertiaEff = 1.0_RK/PrtclIBMProp(itype)%InertiaEff
      MassInFluid= PrtclIBMProp(itype)%MassinFluid
    
      ! linear velocity and position
      linVel1= GPrtcl_linVel(1,pid)
#ifdef MTSA
      if(DryBenchmark .or. GPrtcl_HighSt(pid)=="Y") then
        InertiaEff=1.0_RK/DEMProperty%Prtcl_PureProp(itype)%Inertia
#else
      if(GPrtcl_HighSt(pid)=="Y") then   ! Turn off fluid forces for large St collisions
#endif
        MassEff = 1.0_RK/DEMProperty%Prtcl_PureProp(itype)%Mass
        FpLinAcc= (MassInFluid*MassEff)*GravityToTal
      else
        MassEff = 1.0_RK/PrtclIBMProp(itype)%MassEff
        FpLinAcc= MassEff*GPrtcl_FpForce(pid)+ (MassInFluid*MassEff)*GravityToTal
      endif
      GPrtcl_linAcc(1,pid)= MassEff*GPrtcl_cntctForce(pid)
#ifdef MTSA
      GPrtcl_linVel(1,pid)=linVel1+dt*(FpLinAcc+GPrtcl_linAcc(1,pid))
#else
      GPrtcl_linVel(1,pid)= linVel1 + dt*(FpLinAcc+ TimeIntCoe(1)*GPrtcl_linAcc(1,pid)+ TimeIntCoe(2)*GPrtcl_linAcc(2,pid))
#endif
      GPrtcl_linVel(2,pid)= linVel1
      GPrtcl_linAcc(2,pid)= GPrtcl_linAcc(1,pid)

      ! rotate position
      rotVel1= GPrtcl_rotVel(1,pid)
      GPrtcl_rotAcc(1,pid) = InertiaEff*GPrtcl_torque(pid)
      FpRotAcc = InertiaEff*GPrtcl_FpTorque(pid)
#ifdef MTSA
      if(DryBenchmark .or. GPrtcl_HighSt(pid)=="Y") FpRotAcc=zero_r3
#endif
#ifdef MTSA
      GPrtcl_rotVel(1,pid)=rotVel1+dt*(FpRotAcc+GPrtcl_rotAcc(1,pid))
      GPrtcl_theta(pid)=GPrtcl_theta(pid)+dt*GPrtcl_rotVel(1,pid)
#else
      GPrtcl_rotVel(1,pid)=rotVel1 + dt*(FpRotAcc+ TimeIntCoe(1)*GPrtcl_rotAcc(1,pid)+ TimeIntCoe(2)*GPrtcl_rotAcc(2,pid))
#endif
      GPrtcl_rotVel(2,pid)=rotVel1
      GPrtcl_rotAcc(2,pid)=GPrtcl_rotAcc(1,pid)

#ifdef RotateOnly
      GPrtcl_linVel(1,pid)=zero_r3
#endif
#ifdef ObliqueWallTest
      GPrtcl_linVel(1,pid)%z=0.0_RK
      if(.not.IsRotate) then
        GPrtcl_rotVel(1,pid)=zero_r3
        rMagnitude= 1.0_RK/sqrt(DEM_Opt%Gravity%x*DEM_Opt%Gravity%x+DEM_Opt%Gravity%y*DEM_Opt%Gravity%y)
        rxDir= rMagnitude*DEM_Opt%Gravity%x
        ryDir= rMagnitude*DEM_Opt%Gravity%y
        rMagnitude=sqrt(GPrtcl_linVel(1,pid)%x*GPrtcl_linVel(1,pid)%x+GPrtcl_linVel(1,pid)%y*GPrtcl_linVel(1,pid)%y)
        GPrtcl_linVel(1,pid)%x= rMagnitude*rxDir
        GPrtcl_linVel(1,pid)%y= rMagnitude*ryDir
      endif
#endif
#ifdef MTSA
      if(prescribeVelocity .and. GPrtcl_id(pid)==1) GPrtcl_linVel(1,pid)%y=prescribedY
      ! Eq. (B.8): integrate the position with the updated particle velocity.
      GPrtcl_PosR(pid)=GPrtcl_PosR(pid)+dt*GPrtcl_linVel(1,pid)
#else
      GPrtcl_PosR(pid)=GPrtcl_PosR(pid)+dth*(linVel1+GPrtcl_linVel(1,pid))
#endif
#ifdef ObliqueWallTest    
      if(GPrtcl_PosR(pid)%y<2.0_RK*GPrtcl_PosR(pid)%w) IsRotate=.true.
#endif
    ENDDO

  end subroutine Prtcl_Integrate

#ifdef MTSA
  subroutine MTSA_InitBenchmark()
    integer::pid,id,unit,ierror
    logical::localReleased
    character(128)::filename

    if(CollisionTest==0) return
    if(.not.DEM_Opt%RestartFlag) then
      do pid=1,GPrtcl_list%nlocal
        GPrtcl_usrMark(pid)=1
        if(DryBenchmark .or. StartWithImpactVelocity) then
          GPrtcl_usrMark(pid)=2
          if(GPrtcl_id(pid)==1) then
            GPrtcl_linVel(1:2,pid)=real3(0.0_RK,velocity_in,0.0_RK)
            if(CollisionTest==2) GPrtcl_linVel(1:2,pid)=real3(0.0_RK,-velocity_in,0.0_RK)
          endif
        endif
      enddo
      if(nrank==0 .and. TraceEvery>0) then
        do id=1,DEM_Opt%numPrtcl
          write(filename,'(A,I4.4,A)') trim(DEM_Opt%ResultsDir)//"Collision_",id,".dat"
          open(newunit=unit,file=filename,status='replace',action='write')
          write(unit,'(A)') TraceHeader
          close(unit)
        enddo
      endif
      call MPI_BARRIER(MPI_COMM_WORLD,ierror)
    endif
    localReleased=.false.
    do pid=1,GPrtcl_list%nlocal
      if(GPrtcl_id(pid)==1) localReleased=GPrtcl_usrMark(pid)>=2
    enddo
    call MPI_ALLREDUCE(localReleased,benchmarkReleased,1,MPI_LOGICAL,MPI_LOR,MPI_COMM_WORLD,ierror)
  end subroutine MTSA_InitBenchmark

  subroutine MTSA_ResumeTrace()
    integer::id,unit,ierror
    character(128)::filename
    character(512)::line
    real(RK)::sampleTime

    if(CollisionTest==0 .or. TraceEvery<=0) return
    if(nrank==0) then
      do id=1,DEM_Opt%numPrtcl
        write(filename,'(A,I4.4,A)') trim(DEM_Opt%ResultsDir)//"Collision_",id,".dat"
        open(newunit=unit,file=filename,status='old',action='readwrite',iostat=ierror)
        if(ierror==0) then
          read(unit,'(A)',iostat=ierror) line
          do while(ierror==0)
            read(unit,'(A)',iostat=ierror) line
            if(ierror/=0) exit
            read(line,*,iostat=ierror) sampleTime
            if(ierror/=0 .or. sampleTime>SimTime+max(1.0E-14_RK,abs(SimTime)*1.0E-14_RK)) then
              backspace(unit)
              endfile(unit)
              exit
            endif
          enddo
        else
          open(newunit=unit,file=filename,status='replace',action='write')
          write(unit,'(A)') TraceHeader
        endif
        close(unit)
      enddo
    endif
    call MPI_BARRIER(MPI_COMM_WORLD,ierror)
  end subroutine MTSA_ResumeTrace

  subroutine MTSA_BenchmarkVelocity(prescribeVelocity,prescribedY)
    logical,intent(out)::prescribeVelocity
    real(RK),intent(out)::prescribedY
    real(RK)::localState(5,2),state(5,2),separation(3),domain(3),gap
    integer::pid,id,axis,ierror

    ! Only the particle with global ID 1 is prescribed. Its release marker
    ! travels with the particle and is stored in the existing restart record.
    prescribeVelocity=.false.
    prescribedY=0.0_RK
    if(benchmarkReleased) return
    localState=0.0_RK
    do pid=1,GPrtcl_list%nlocal
      id=GPrtcl_id(pid)
      localState(:,id)=[GPrtcl_PosR(pid)%x,GPrtcl_PosR(pid)%y,GPrtcl_PosR(pid)%z, &
                        GPrtcl_PosR(pid)%w,real(GPrtcl_usrMark(pid),RK)]
    enddo
    call MPI_ALLREDUCE(localState,state,10,real_type,MPI_SUM,MPI_COMM_WORLD,ierror)
    prescribeVelocity=state(5,1)<2.0_RK
    prescribedY=velocity_in*(1.0_RK-exp(-40.0_RK*SimTime))
    if(CollisionTest==1) then
      separation=state(1:3,2)-state(1:3,1)
      domain=[xlx,yly,zlz]
      do axis=1,3
        if(DEM_Opt%IsPeriodic(axis)) separation(axis)=separation(axis)-domain(axis)*anint(separation(axis)/domain(axis))
      enddo
      gap=sqrt(sum(separation**2))-state(4,1)-state(4,2)
    else
      gap=state(2,1)-state(4,1)
      prescribedY=-prescribedY
    endif
    if(gap<=state(4,1)) prescribeVelocity=.false.
    if(.not.prescribeVelocity) then
      benchmarkReleased=.true.
      do pid=1,GPrtcl_list%nlocal
        if(GPrtcl_id(pid)==1) GPrtcl_usrMark(pid)=2
      enddo
    endif
  end subroutine MTSA_BenchmarkVelocity

  subroutine MTSA_TraceBenchmark(iteration)
    integer,intent(in)::iteration
    integer::pid,unit
    character(128)::filename

    if(CollisionTest==0 .or. TraceEvery<=0) return
    if(mod(iteration,TraceEvery)/=0) return
    do pid=1,GPrtcl_list%nlocal
      write(filename,'(A,I4.4,A)') trim(DEM_Opt%ResultsDir)//"Collision_",GPrtcl_id(pid),".dat"
      open(newunit=unit,file=filename,status='unknown',position='append',action='write')
      write(unit,'(17ES24.15,1X,I2)') SimTime,GPrtcl_PosR(pid),GPrtcl_linVel(1,pid), &
        GPrtcl_rotVel(1,pid),GPrtcl_cntctForce(pid),GPrtcl_FpForce(pid),GPrtcl_usrMark(pid)-1
      close(unit)
    enddo
  end subroutine MTSA_TraceBenchmark
#endif
end module Prtcl_Integration
