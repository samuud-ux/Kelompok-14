! TSAIR: Perhitungan & Klasifikasi Sifat Fisika Air Laut (Densitas & Diagram T-S)
! OS2103 Pemrograman dan Oseanografi Komputasi
! Densitas: EOS-80 (UNESCO) pada tekanan permukaan (p = 0), sigma-t = rho - 1000
module eos
  implicit none
  integer, parameter :: dp = kind(1.0d0)
contains
  function rho(s,t) result(r)
    real(dp), intent(in) :: s,t
    real(dp) :: r,rw,a,b
    rw = 999.842594_dp + t*(6.793952d-2 + t*(-9.095290d-3 + t*(1.001685d-4 &
         + t*(-1.120083d-6 + t*6.536332d-9))))
    a  = 8.24493d-1 + t*(-4.0899d-3 + t*(7.6438d-5 + t*(-8.2467d-7 + t*5.3875d-9)))
    b  = -5.72466d-3 + t*(1.0227d-4 - t*1.6546d-6)
    r  = rw + a*s + b*s*sqrt(s) + 4.8314d-4*s*s
  end function
  function sigmat(s,t) result(g)
    real(dp), intent(in) :: s,t
    real(dp) :: g
    g = rho(s,t) - 1000.0_dp
  end function
  ! Newton-Raphson: cari S sehingga sigma-t(S,T) = target (turunan beda pusat)
  subroutine newton_s(target,t,s,iter,ok)
    real(dp), intent(in) :: target,t
    real(dp), intent(out) :: s
    integer, intent(out) :: iter
    logical, intent(out) :: ok
    real(dp), parameter :: h=1.0d-4, tol=1.0d-8
    real(dp) :: f,df,ds
    s = 30.0_dp; ok = .false.
    do iter = 1,50
      f  = sigmat(s,t) - target
      df = (sigmat(s+h,t)-sigmat(s-h,t))/(2*h)
      ds = f/df
      s  = max(s-ds, 0.0_dp)
      if (abs(ds) < tol) then
        ok = .true.; return
      end if
    end do
  end subroutine
  ! Bagi dua pada interval S 0-45, pembanding Newton-Raphson
  subroutine bisect_s(target,t,s,iter,ok)
    real(dp), intent(in) :: target,t
    real(dp), intent(out) :: s
    integer, intent(out) :: iter
    logical, intent(out) :: ok
    real(dp) :: lo,hi
    lo=0; hi=45; iter=0; s=0
    ok = (sigmat(lo,t)-target)*(sigmat(hi,t)-target) <= 0
    if (.not.ok) return
    do while (hi-lo > 1.0d-8 .and. iter < 100)
      s = 0.5_dp*(lo+hi); iter = iter+1
      if ((sigmat(lo,t)-target)*(sigmat(s,t)-target) <= 0) then
        hi = s
      else
        lo = s
      end if
    end do
  end subroutine
  ! Klasifikasi SEDERHANA berdasarkan ambang T-S (sesuaikan dengan literatur wilayah)
  function massa_air(s,t) result(n)
    real(dp), intent(in) :: s,t
    character(len=28) :: n
    if (t >= 25) then
      n = 'Air Permukaan Hangat'
    else if (t >= 15 .and. s >= 34.7_dp) then
      n = 'Subtropis (maks. salinitas)'
    else if (t >= 15) then
      n = 'Termoklin Atas'
    else if (t >= 6 .and. s <= 34.55_dp) then
      n = 'Intermediet (min. salinitas)'
    else if (t >= 6) then
      n = 'Termoklin Bawah'
    else
      n = 'Air Dalam'
    end if
  end function
end module

program tsair
  use eos
  implicit none
  integer, parameter :: nmax = 1000
  real(dp) :: z(nmax),t(nmax),s(nmax),sg(nmax)
  integer :: n,pilih,ios
  do
    print *
    print *, '=== SIFAT FISIKA AIR LAUT & DIAGRAM T-S ==='
    print *, '1. Hitung satu sampel'
    print *, '2. Olah profil CTD (file) dan buat diagram T-S'
    print *, '3. Uji verifikasi dan konvergensi'
    print *, '0. Keluar'
    write(*,'(a)',advance='no') ' Pilihan: '
    read(*,*,iostat=ios) pilih
    if (ios < 0) exit
    if (ios > 0) cycle
    select case (pilih)
    case (1); call satu()
    case (2); call profil()
    case (3); call uji()
    case (0); exit
    case default; print *, 'Pilihan tidak dikenal.'
    end select
  end do
contains
  logical function valid(sv,tv)
    real(dp), intent(in) :: sv,tv
    valid = sv >= 0 .and. sv <= 42 .and. tv >= -2 .and. tv <= 40
  end function

  subroutine satu()
    real(dp) :: sv,tv
    write(*,'(a)',advance='no') ' Salinitas (PSU) dan suhu (C): '
    read(*,*,iostat=ios) sv,tv
    if (ios /= 0) then
      print *, 'Masukan harus dua angka.'; return
    end if
    if (.not.valid(sv,tv)) then
      print *, 'Di luar rentang EOS-80 (S 0-42, T -2 s.d. 40).'; return
    end if
    print '(a,f10.4,a)', ' Densitas    : ', rho(sv,tv), ' kg/m3'
    print '(a,f10.4)',   ' Sigma-t     : ', sigmat(sv,tv)
    print '(a,a)',       ' Klasifikasi : ', massa_air(sv,tv)
  end subroutine

  subroutine baca(nama)
    character(len=*), intent(in) :: nama
    character(len=200) :: baris
    real(dp) :: a,b,c
    integer :: u,e
    n = 0
    u = 11
    open(unit=u,file=nama,status='old',iostat=e)
    if (e /= 0) then
      print *, 'File tidak ditemukan: ', trim(nama); return
    end if
    do
      read(u,'(a)',iostat=e) baris
      if (e /= 0 .or. n == nmax) exit
      read(baris,*,iostat=e) a,b,c      ! kedalaman, suhu, salinitas
      if (e /= 0) cycle                 ! lewati header / baris rusak
      if (.not.valid(c,b)) cycle
      if (n > 0) then
        if (a <= z(n)) cycle            ! kedalaman harus menaik
      end if
      n = n+1; z(n)=a; t(n)=b; s(n)=c
    end do
    close(u)
  end subroutine

  subroutine profil()
    character(len=200) :: nama
    integer :: i,u,i1,i2
    real(dp) :: n2,luas,zq,w
    write(*,'(a)',advance='no') ' Nama file (mis. data/ctd.txt): '
    read(*,'(a)',iostat=ios) nama
    if (ios /= 0) return
    call baca(trim(nama))
    if (n < 2) then
      print *, 'Data valid kurang dari 2 baris.'; return
    end if
    do i=1,n
      sg(i) = sigmat(s(i),t(i))
    end do
    u = 12
    open(unit=u,file='hasil.csv',status='replace',iostat=ios)
    if (ios /= 0) then
      print *, 'Tidak bisa menulis hasil.csv'; return
    end if
    write(u,'(a)') 'kedalaman_m,suhu_C,salinitas,sigma_t,N2_s-2,massa_air'
    print '(a)', '   z(m)    T(C)      S   sigma-t    N2(s^-2)  Massa air'
    do i=1,n
      i1 = max(i-1,1); i2 = min(i+1,n)  ! beda pusat; maju/mundur di ujung
      n2 = 9.81_dp/1025.0_dp*(sg(i2)-sg(i1))/(z(i2)-z(i1))
      print '(f7.1,f8.2,f8.2,f9.3,es12.3,2x,a)', z(i),t(i),s(i),sg(i),n2,massa_air(s(i),t(i))
      write(u,'(f10.1,",",f10.3,",",f10.3,",",f10.4,",",es11.3,",",a)') &
           z(i),t(i),s(i),sg(i),n2,trim(massa_air(s(i),t(i)))
    end do
    close(u)
    luas = 0                              ! integrasi trapesium
    do i=1,n-1
      luas = luas + 0.5_dp*(sg(i)+sg(i+1))*(z(i+1)-z(i))
    end do
    print '(a,f8.4)', ' Sigma-t rata-rata terbobot kedalaman: ', luas/(z(n)-z(1))
    zq = 0.5_dp*(z(1)+z(n))               ! interpolasi linear
    do i=1,n-1
      if (zq >= z(i) .and. zq <= z(i+1)) then
        w = (zq-z(i))/(z(i+1)-z(i))
        print '(a,f7.1,a,f8.4)', ' Sigma-t interpolasi pada z =', zq, ' m: ', &
        &sg(i)+w*(sg(i+1)-sg(i))
        exit
      end if
    end do
    call diagram()
    print *, 'Tersimpan: hasil.csv dan diagram_ts.svg'
  end subroutine

  subroutine diagram()
    integer :: u,k,j,i,it
    real(dp) :: smin,smax,tmin,tmax,tv,sv,x,y,xl,yl
    logical :: ok,pena
    smin = minval(s(1:n))-0.5_dp; smax = maxval(s(1:n))+0.5_dp
    tmin = minval(t(1:n))-2;      tmax = maxval(t(1:n))+2
    u = 13
    open(unit=u,file='diagram_ts.svg',status='replace',iostat=ios)
    if (ios /= 0) return
    write(u,'(a)') '<svg xmlns="http://www.w3.org/2000/svg" width="800" height="600" &
        &font-family="Arial" font-size="12">'
    write(u,'(a)') '<rect width="800" height="600" fill="white"/><rect x="80" y="40" width="680" &
        &height="500" fill="none" stroke="black"/>'
    write(u,'(a)') '<text x="420" y="25" text-anchor="middle" font-size="16">Diagram T-S (garis: &
        &isopiknal sigma-t)</text>'
    write(u,'(a)') '<text x="420" y="585" text-anchor="middle">Salinitas (PSU)</text><text x="20" &
        &y="290">T (C)</text>'
    do k=0,5
      sv = smin+k*(smax-smin)/5; tv = tmin+k*(tmax-tmin)/5
      write(u,'("<text x=""",f10.1,""" y=""558"" text-anchor=""middle"">",f6.2,"</text>")') px(sv,&
        &smin,smax), sv
      write(u,'("<text x=""72"" y=""",f10.1,""" text-anchor=""end"">",f6.1,"</text>")') py(tv,&
        &tmin,tmax)+4, tv
    end do
    do k=15,32                              ! isopiknal dari Newton-Raphson
      pena = .false.
      do j=0,100
        tv = tmin+j*(tmax-tmin)/100
        call newton_s(real(k,dp),tv,sv,it,ok)
        if (ok .and. sv >= smin .and. sv <= smax) then
          x = px(sv,smin,smax); y = py(tv,tmin,tmax)
          if (pena) then
            write(u,'("<line x1=""",f10.1,""" y1=""",f10.1,""" x2=""",f10.1,""" y2=""",f10.1,""" &
        &stroke=""gray""/>")') &
                 xl, yl, x, y
          else
            write(u,'("<text x=""",f10.1,""" y=""",f10.1,""" fill=""gray"">",i4,"</text>")') x+2,&
        &y-2,k
          end if
          xl = x; yl = y; pena = .true.
        else
          pena = .false.
        end if
      end do
    end do
    do i=1,n
      write(u,'("<circle cx=""",f10.1,""" cy=""",f10.1,""" r=""4"" fill=""#c0392b""/>")') &
           px(s(i),smin,smax), py(t(i),tmin,tmax)
      write(u,'("<text x=""",f10.1,""" y=""",f10.1,""" font-size=""10"">",i4," m</text>")') &
           px(s(i),smin,smax)+6, py(t(i),tmin,tmax)+4, nint(z(i))
    end do
    write(u,'(a)') '</svg>'
    close(u)
  end subroutine

  function px(v,a,b) result(p)
    real(dp), intent(in) :: v,a,b
    real(dp) :: p
    p = 80 + 680*(v-a)/(b-a)
  end function
  function py(v,a,b) result(p)
    real(dp), intent(in) :: v,a,b
    real(dp) :: p
    p = 540 - 500*(v-a)/(b-a)
  end function

  subroutine uji()
    real(dp) :: sv,target
    integer :: it
    logical :: ok
    print '(a,f11.5,a)', ' rho(35,5) =', rho(35.0_dp,5.0_dp), '  acuan UNESCO 1027.67547'
    print '(a,f11.5,a)', ' rho(0,5)  =', rho(0.0_dp,5.0_dp),  '  acuan UNESCO  999.96675'
    target = sigmat(35.0_dp,5.0_dp)
    call newton_s(target,5.0_dp,sv,it,ok)
    print '(a,f12.8,a,i4)', ' Newton-Raphson: S =', sv, '  iterasi = ', it
    call bisect_s(target,5.0_dp,sv,it,ok)
    print '(a,f12.8,a,i4)', ' Bagi dua      : S =', sv, '  iterasi = ', it
  end subroutine
end program