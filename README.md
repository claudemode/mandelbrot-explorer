# mandelbrot-explorer

「NYANOVA（ニャノヴァ）」のブログで公開している **マンデルブロ・エクスプローラー** の、フォートラン版の計算プログラムです。

The Fortran version of **Mandelbrot Explorer**, published on the blog “NYANOVA”.

- 日本語の記事 / Japanese article: https://nyankokoubou.blogspot.com/2026/11/mandelbrot-explorer.html
- English article: https://nyankokoubou.blogspot.com/2026/11/mandelbrot-explorer-en.html

## ファイル / File

| ファイル / File | 内容 / Contents |
|---|---|
| `mandelbrot_gpu.f90` | マンデルブロ集合を計算して `mandelbrot.bmp` に保存します。`do concurrent` で書いてあるので、コンパイルの指定だけで CPU でも NVIDIA の GPU でも動きます。 / Computes the Mandelbrot set and saves `mandelbrot.bmp`. Written with `do concurrent`, so it runs on the CPU or on an NVIDIA GPU depending only on the compiler options. |

## 使い方 / Usage

```sh
# GPU (NVIDIA HPC SDK)
nvfortran -O3 -stdpar=gpu -gpu=managed mandelbrot_gpu.f90 -o mandel_gpu

# CPU (all cores)
nvfortran -O3 -stdpar=multicore mandelbrot_gpu.f90 -o mandel_cpu

# gfortran (no GPU)
gfortran -O3 -march=native mandelbrot_gpu.f90 -o mandel_gfortran

# 実行 / Run:  width height max_iterations span center_x center_y skip
./mandel_gpu 1920 1080 2000 0.01 -0.743643887037151 0.131825904205330 2
```

ブログのページの「この場所をフォートラン版で描く」に、いま見ている場所のコマンドが出ます。

The blog page shows the command for the place you are viewing, under “Draw this location with the Fortran version”.

### 検算 / Checking the numbers

ページの「フォートラン版との検算」と同じ数字(内側の点 12626 / 外側の値の合計 57344003.3451)を出すには、FMA を使わずに作ります。ふつうに作ると FMA のために少しずれますが、計算のまちがいではありません。

To get the same check numbers as the page (12626 points inside / sum 57344003.3451), build without FMA. A normal build shifts them slightly because of FMA; this is not a calculation error.

```sh
nvfortran -O3 -stdpar=gpu -gpu=managed,nofma mandelbrot_gpu.f90 -o mandel_check
# or: gfortran -O3 -ffp-contract=off mandelbrot_gpu.f90 -o mandel_check
./mandel_check 960 540 1000 0.01 -0.743643887037151 0.131825904205330
```

## 著作権・利用について / Copyright and terms of use

© 2026 加藤竹志（Takeshi Kato）

- 個人での利用(読む・コンパイルする・動かす・勉強に使う)は自由です。 / Personal use (reading, compiling, running, studying) is free.
- 無断での再配布(他のサイトへのアップロード、配布物への同梱などを含む)、自分が作ったものとしての公開、許可のない販売は禁止します。 / Redistribution without permission (including uploading to other sites or bundling), publishing it as your own work, and selling it without permission are prohibited.
- 引用するときは、ブログ「NYANOVA（ニャノヴァ）」の名前とURLを書いてください。 / When quoting, please credit the blog “NYANOVA” (https://nyankokoubou.blogspot.com/).
- 動作や結果の正確さは保証しません。ご自身の判断でお使いください。 / No warranty is given. Use at your own risk.

くわしくは / Details: https://nyankokoubou.blogspot.com/p/httpsnyankokoubou.html
