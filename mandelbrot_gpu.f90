! ============================================================
!  マンデルブロ集合 (フォートラン版 / GPU対応)
!  © 2026 加藤竹志（Takeshi Kato）
!
!  do concurrent で書いてあるので、コンパイルの指定だけで
!  CPU(1コア / 複数コア)でも NVIDIA の GPU でも動きます。
!
!  コンパイルのしかた
!    GPUで動かす (NVIDIA HPC SDK):
!        nvfortran -O3 -stdpar=gpu -gpu=managed mandelbrot_gpu.f90 -o mandel_gpu
!    CPUの全コアで動かす:
!        nvfortran -O3 -stdpar=multicore mandelbrot_gpu.f90 -o mandel_cpu
!    gfortran で動かす (GPUは使わない・比べる用):
!        gfortran -O3 -march=native mandelbrot_gpu.f90 -o mandel_gfortran
!
!  HTML版と「検算用の数字」をぴったり同じにしたいとき
!    ふつうに作ると、コンパイラが FMA (掛け算と足し算をまとめて1回で計算する命令) を使い、
!    数の丸め方が少し変わります。集合の境目の点は、ほんの少しのちがいで結果が変わるので、
!    内側の点の数や合計が少しずれます (例: 12626 → 12640)。計算の間違いではありません。
!    同じ数字を出すには、FMA を使わない指定をつけて作ります:
!        nvfortran -O3 -stdpar=gpu -gpu=managed,nofma mandelbrot_gpu.f90 -o mandel_check
!        gfortran  -O3 -ffp-contract=off mandelbrot_gpu.f90 -o mandel_check
!    HTML版の検算と同じ設定で実行します:
!        ./mandel_check 960 540 1000 0.01 -0.743643887037151 0.131825904205330
!    → 集合の内側の点の数 12626 / 外側の値の合計 57344003.3451
!    (GPUでは log の計算のしかたがCPUと少しちがうため、合計の最後の桁がずれることがあります)
!
!  実行のしかた (数字は省略できます。左から順に指定)
!        ./mandel_gpu  幅  高さ  最大回数  表示はば  中心x  中心y  内側を省く
!    例: ./mandel_gpu 1920 1080 2000 0.01 -0.743643887037151 0.131825904205330 2
!    内側を省く: 0=省かない 1=本体と丸だけ 2=さらに回りだしたら止める (省略時は 2)
!
!  できるもの
!    mandelbrot.bmp  … 画像 (ふつうの画像ソフトで開けます)
!    画面に計算時間と「検算用の数字」を表示します
! ============================================================
module mandel_mod
  use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real64
  implicit none
  ! 計算の細かさ。GeForce など倍精度が遅いGPUでは real32 にすると速くなります。
  ! (real32 にするときは上の only: の行に real32 を足してください)
  integer, parameter :: wp = real64

contains

  ! 1点ぶんの計算。z = z*z + c をくり返し、飛び出すまでの回数をなめらかな数で返す。
  ! 飛び出さない点(集合の内側)は -1 を返す。
  !
  ! skip : 内側を省く工夫 (結果は変わらず、速くなる)
  !   0 = 省かない
  !   1 = 大きなハート形の本体と、その左の丸は、式だけで内側と判定して計算しない
  !   2 = さらに、同じ場所に戻ってきた(ぐるぐる回っている)点を内側として打ち切る
  ! eps  : 「同じ場所」とみなす近さ
  pure function smooth_iter(cr, ci, maxit, skip, eps) result(v)
    real(wp), intent(in) :: cr, ci, eps
    integer,  intent(in) :: maxit, skip
    real(wp) :: v
    real(wp) :: zr, zi, zr2, zi2, q, sr, si
    integer  :: n, nxt
    logical  :: cyc

    if (skip >= 1) then
      q = (cr - 0.25_wp)**2 + ci * ci
      if (q * (q + (cr - 0.25_wp)) <= 0.25_wp * ci * ci .or. (cr + 1.0_wp)**2 + ci * ci <= 0.0625_wp) then
        v = -1.0_wp
        return
      end if
    end if

    zr = 0.0_wp; zi = 0.0_wp; zr2 = 0.0_wp; zi2 = 0.0_wp
    sr = 0.0_wp; si = 0.0_wp
    n = 0; nxt = 8; cyc = .false.
    do while (n < maxit .and. zr2 + zi2 <= 1.0e4_wp)
      zi  = 2.0_wp * zr * zi + ci
      zr  = zr2 - zi2 + cr
      zr2 = zr * zr
      zi2 = zi * zi
      n = n + 1
      if (skip >= 2) then
        if (abs(zr - sr) < eps .and. abs(zi - si) < eps) then
          cyc = .true.
          exit
        end if
        if (n == nxt) then
          sr = zr; si = zi; nxt = nxt * 2
        end if
      end if
    end do

    if (cyc .or. n >= maxit) then
      v = -1.0_wp
    else
      v = real(n, wp) + 1.0_wp - log(0.5_wp * log(zr2 + zi2)) / log(2.0_wp)
    end if
  end function smooth_iter

  ! 0〜255 の整数を、符号つき1バイトの値にする
  pure function to_byte(c) result(b)
    integer, intent(in) :: c
    integer(int8) :: b
    if (c > 127) then
      b = int(c - 256, int8)
    else
      b = int(c, int8)
    end if
  end function to_byte

  ! 色をつける (HTML版と同じ式)。v が -1 なら黒。
  pure subroutine colorize(v, r, g, b)
    real(wp), intent(in)  :: v
    integer,  intent(out) :: r, g, b
    real(wp) :: t
    real(wp), parameter :: tau = 6.283185307179586_wp
    if (v < 0.0_wp) then
      r = 0; g = 0; b = 0
    else
      t = v * 0.04_wp
      r = nint(255.0_wp * (0.5_wp + 0.5_wp * cos(tau * (t + 0.00_wp))))
      g = nint(255.0_wp * (0.5_wp + 0.5_wp * cos(tau * (t + 0.10_wp))))
      b = nint(255.0_wp * (0.5_wp + 0.5_wp * cos(tau * (t + 0.20_wp))))
    end if
  end subroutine colorize

  ! 24ビットのBMP画像として保存する (v(i,j) の j=1 が画像の一番上)
  subroutine write_bmp(fname, v, w, h)
    character(len=*), intent(in) :: fname
    real(wp), intent(in) :: v(:,:)
    integer,  intent(in) :: w, h
    integer :: u, i, j, r, g, b, pad, rowbytes
    integer(int8) :: padbytes(3)

    rowbytes = 3 * w
    pad = mod(4 - mod(rowbytes, 4), 4)
    padbytes = 0_int8

    open(newunit=u, file=fname, access='stream', form='unformatted', status='replace')
    write(u) 'BM'
    write(u) int(54 + (rowbytes + pad) * h, int32)   ! ファイル全体の大きさ
    write(u) 0_int32                                 ! 予約
    write(u) 54_int32                                ! 画像データの開始位置
    write(u) 40_int32                                ! ヘッダーの大きさ
    write(u) int(w, int32)
    write(u) int(h, int32)
    write(u) 1_int16                                 ! 面の数
    write(u) 24_int16                                ! 1画素のビット数
    write(u) 0_int32                                 ! 圧縮なし
    write(u) int((rowbytes + pad) * h, int32)
    write(u) 2835_int32, 2835_int32                  ! 解像度 (72dpi くらい)
    write(u) 0_int32, 0_int32

    do j = h, 1, -1                                  ! BMPは下の行から書く
      do i = 1, w
        call colorize(v(i, j), r, g, b)
        write(u) to_byte(b), to_byte(g), to_byte(r)  ! 青・緑・赤の順
      end do
      if (pad > 0) write(u) padbytes(1:pad)
    end do
    close(u)
  end subroutine write_bmp

end module mandel_mod


program mandelbrot_gpu
  use mandel_mod
  implicit none

  integer :: w, h, maxit, i, j, rep, skip
  integer, parameter :: nrep = 3
  real(wp) :: span, cx, cy, dx, checksum, eps
  integer  :: n_inside
  real(wp), allocatable :: v(:,:)
  integer(int64) :: t0, t1, rate
  real(wp) :: sec, best

  ! ---- 設定 (なにも指定しなければ「タツノオトシゴの谷」付近) ----
  w = 1920; h = 1080; maxit = 2000; skip = 2
  span = 0.01_wp
  cx = -0.743643887037151_wp
  cy =  0.131825904205330_wp
  call read_args()

  allocate(v(w, h), stat=i)
  if (i /= 0) call fail('画像が大きすぎて、メモリーが足りません')
  dx = span / real(w, wp)          ! 1画素の大きさ
  eps = min(1.0e-13_wp, 0.1_wp * dx)   ! 「同じ場所に戻った」とみなす近さ (内側を省く工夫 2 で使う)

  print '(a,i0,a,i0,a,i0,a)', '画像 ', w, ' x ', h, ' / 最大回数 ', maxit, ' 回'
  print '(a,es12.4,a,f20.15,a,f20.15,a)', '表示はば ', span, ' / 中心 (', cx, ', ', cy, ')'
  print '(a,i0,a)', '内側を省く: ', skip, ' (0=省かない 1=本体と丸 2=さらに回りだしたら止める)'

  ! ---- 計算 (ここがGPUで動く部分) ----
  ! 1回目はGPUの準備の時間が入るので、数回くり返して比べる
  best = huge(1.0_wp)
  do rep = 1, nrep
    call system_clock(t0, rate)
    do concurrent (j = 1:h, i = 1:w)
      v(i, j) = smooth_iter(cx + (real(i, wp) - 0.5_wp - 0.5_wp * real(w, wp)) * dx, &
                            cy + (0.5_wp * real(h, wp) - (real(j, wp) - 0.5_wp)) * dx, &
                            maxit, skip, eps)
    end do
    call system_clock(t1)
    sec = real(t1 - t0, wp) / real(rate, wp)
    best = min(best, sec)
    print '(a,i0,a,f9.4,a)', '  計算 ', rep, ' 回目: ', sec, ' 秒'
  end do

  ! ---- 検算用の数字 ----
  ! FMAを使わずに作ると、HTML版のCPUモードと同じ数字になる (先頭の説明を参照)
  n_inside = count(v < 0.0_wp)
  checksum = sum(v, mask = v >= 0.0_wp)
  print '(a,i0)',       '集合の内側の点の数 : ', n_inside
  print '(a,f18.4)',    '外側の値の合計     : ', checksum
  print '(a,f9.4,a,f8.2,a)', '一番速かった時間   : ', best, ' 秒 (', &
        real(w, wp) * real(h, wp) / best / 1.0e6_wp, ' 百万画素/秒)'

  call write_bmp('mandelbrot.bmp', v, w, h)
  print '(a)', 'mandelbrot.bmp に保存しました'

contains

  ! コマンドの数字を読む。読めない値や、ありえない値なら、理由を表示して止める。
  subroutine read_args()
    integer :: k
    integer(int64) :: rowb, total
    do k = 1, min(7, command_argument_count())
      call read_one(k)
    end do
    if (w < 1 .or. h < 1) call fail('幅と高さは 1 以上の整数にしてください')
    ! BMPファイル全体の大きさ (行の余白とヘッダーも含む) を、
    ! あふれない広い整数で計算して確かめる
    rowb  = 3_int64 * int(w, int64)
    rowb  = rowb + mod(4_int64 - mod(rowb, 4_int64), 4_int64)
    total = 54_int64 + rowb * int(h, int64)
    if (total > int(huge(0_int32), int64)) &
      call fail('画像が大きすぎます (BMPに保存できる大きさをこえます)')
    if (maxit < 1) call fail('最大回数は 1 以上の整数にしてください')
    if (.not. (span > 0.0_wp .and. span < huge(span))) call fail('表示はばは 0 より大きい数にしてください')
    if (.not. (abs(cx) < huge(cx) .and. abs(cy) < huge(cy))) &
      call fail('中心x・中心y は、ふつうの数にしてください')
    if (skip < 0 .or. skip > 2) call fail('内側を省く は 0・1・2 のどれかにしてください')
  end subroutine read_args

  subroutine read_one(k)
    integer, intent(in) :: k
    character(len=64) :: a
    character(len=200) :: msg
    integer :: ios, alen
    call get_command_argument(k, a, alen)
    ! 長すぎる値・数に使わない文字(「,」や空白など)がまざった値は、読む前にはねる
    ios = 0
    if (alen < 1 .or. alen > len(a)) then
      ios = 1
    else if (k <= 3 .or. k == 7) then
      if (verify(a(1:alen), '0123456789+-') /= 0) ios = 1          ! 整数 (幅・高さ・最大回数・内側を省く)
    else
      if (verify(a(1:alen), '0123456789+-.eEdD') /= 0) ios = 1     ! 小数 (表示はば・中心x・中心y)
    end if
    if (ios /= 0) then
      write(msg, '(i0,a,a,a)') k, ' 番目の値「', a(1:min(alen, len(a))), '」を数として読めません'
      call fail(trim(msg))
    end if
    select case (k)
    case (1); read(a, *, iostat=ios) w
    case (2); read(a, *, iostat=ios) h
    case (3); read(a, *, iostat=ios) maxit
    case (4); read(a, *, iostat=ios) span
    case (5); read(a, *, iostat=ios) cx
    case (6); read(a, *, iostat=ios) cy
    case default; read(a, *, iostat=ios) skip
    end select
    if (ios /= 0) then
      write(msg, '(i0,a,a,a)') k, ' 番目の値「', trim(a), '」を数として読めません'
      call fail(trim(msg))
    end if
  end subroutine read_one

  subroutine fail(msg)
    character(len=*), intent(in) :: msg
    print '(a,a)', 'エラー: ', msg
    print '(a)', '使い方: ./mandel_gpu 幅 高さ 最大回数 表示はば 中心x 中心y 内側を省く'
    stop 1
  end subroutine fail

end program mandelbrot_gpu
