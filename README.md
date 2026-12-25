# merinowelsh-lab

Giả thuyết Merino–Welsh nhân tính ở quy mô nhỏ, census exact: với đồ thị
không cầu/không vòng lặp, `A` = số định hướng không chu trình, `D` = số
định hướng cyclic toàn phần, `B` = số rừng khung cực đại; kiểm chứng
`A·D ≥ B²` trên mọi đồ thị đơn liên thông không cầu `n ≤ 7`, census đa
đồ thị nhỏ, subdivision, deletion–contraction và bậc kỳ vọng cây khung.

**English summary.** Exact small-scale laboratory for the multiplicative
Merino–Welsh conjecture, self-formalised from the abstract of da Fonseca
and Goyal (arXiv:2612.39953). Census of all 577 unlabelled connected
bridgeless simple graphs on `n ≤ 7` vertices: no violation of
`A·D ≥ B²`, and the ratio is bounded well away from 1 — minimum `4/3`
(the triangle, the only graph below `3/2`; only 7 graphs below 2), with
per-`n` minima `4/3, 27/16, 16/9, 511/256, 681/320` for `n = 3..7`,
attained by the triangle, diamond, bowtie, `K_{2,4}`, `K_{2,5}`; the
second minima are `C4`, `K_{2,3}` plus the hub edge, `K_{2,4}` plus the
hub edge, and the 3-triangle bowtie `(4/3)^3`. Minimum ratio grows with
cyclomatic number (`4/3` at 1 to `≈29.93` at 15, `K7`). Closed forms:
`K_{2,k}` has `A = 2·3^k − 2^k`, `D = 2^k − 2`, `B = k·2^{k−1}` (ratio
`7/4, 23/12, 511/256, 681/320, …` increasing), bowtie of `k` triangles
ratio exactly `(4/3)^k`, cycles `(2^n−2, 2, n)`, wheels `A = D`.
Multigraph census (2 vertices multiplicity ≤ 8, 3 vertices ≤ 4,
4 vertices ≤ 2): still no violation, minimum ratio exactly 1, and
equality holds **exactly for doubled trees** (every tree edge doubled:
`A = D = B = 2^{n−1}`); hence `max (B²/(AD))^{1/ex} = 1` in census, far
below the abstract's `(15/14)` factor — at this scale the factor is
proof slack, not sharpness. Subdivision: `D` is invariant, while
replacing an ordinary edge by a path of length `L` branches as
`A: (2^L−1)A_del + A_con`, `B: L·B_del + B_con`, so the full
2-subdivision (`L = 3`) is nowhere near tight (census minima `≈11.39`
and `≈28.85`). Deletion–contraction stalls exactly as the abstract
describes: `1628/6877` census edges (23.7%) have `D(G−e) = 0` or
`A(G/e) = 0`, 20 graphs stall at every edge, and elsewhere
`B²/(AD) ≤ max(B_del²/(A_del D_del), B_con²/(A_con D_con))` with
0 violations (Cauchy–Schwarz step). Expected spanning-tree degrees sum
to `2n−2` exactly on all 577 graphs; only `119/577` have all expected
degrees `≤ 2`. Random bridgeless graphs (`n = 10, 12`) have median ratio
`≈6.23, 9.50`; local search from `K_{2,n−2}` at `n = 8, 9, 10` finds no
improving edge flip. Bridges kill `D` and loops kill `A`, so both
hypotheses are load-bearing. Pure standard library; 18 unit tests;
benchmark of 10 tables in about 8 seconds.

## Nguồn và phạm vi

- Bài báo: Carlos M. da Fonseca, Dev D. Goyal, *The multiplicative
  Merino-Welsh conjecture for simple graphs*, arXiv:2612.39953
  (nộp 23/12/2026), https://arxiv.org/abs/2612.39953
- Chỉ đọc abstract. Abstract khẳng định (của tác giả, chưa tái lập chứng
  minh): với đa đồ thị hữu hạn không vòng lặp/không cầu, giả thuyết
  Conde–Merino `A(G)D(G) ≥ B(G)²` đúng cho mọi đồ thị đơn không cầu
  (nên đúng cho full 2-subdivision `S(H)` của mọi đa đồ thị không cầu
  `H`); tổng quát `B(G)² ≤ (15/14)^{ex(G)} A(G)D(G)` với `ex` là parallel
  excess. Deletion–contraction thường bị kẹt khi mọi cạnh thuộc cặp song
  song hoặc 2-edge-cut; chứng minh dùng quy nạp trên tỉ số có trọng số,
  rút về `S(H)` với `H` 4-edge-connected, multiplicity ≤ 2, chứng chỉ
  sao hữu tỉ, discharging `1/80` và tổng bậc kỳ vọng cây khung vượt
  `2|V(H)|−2`. Lab không tái lập chứng chỉ sao/discharging/cone của bài
  báo (cần toàn văn); lab tự hình thức hoá định nghĩa `A/D/B` như trên
  và kiểm chứng exact ở quy mô nhỏ.
- Quy ước lab: `A = T_G(2,0)`, `D = T_G(0,2)`, `B = T_G(1,1)` với đa
  thức Tutte; `A/D` tính bằng deletion–contraction (vòng lặp làm `A = 0`,
  cầu làm `D = 0`), `B` bằng Kirchhoff/Bareiss, đối chiếu công thức tập
  con Tutte và liệt kê định hướng/rừng trên đồ thị nhỏ (0 sai lệch).
  Đồ thị đơn không đẳng cấu sinh bằng orderly generation + canonical
  form (lớp bậc tinh chỉnh 1-WL), số lượng khớp dãy `1,2,4,11,34,156,1044`.

## Kết quả chính

1. **Census đồ thị đơn n ≤ 7** (577 đồ thị liên thông không cầu):
   0 vi phạm; tỉ số cực tiểu toàn cục `4/3` tại tam giác, chỉ 7 đồ thị
   tỉ số `< 2` và 1 đồ thị `< 3/2`. Cực tiểu theo `n` tăng dần
   `4/3, 27/16, 16/9, 511/256, 681/320` (tam giác, diamond, bowtie,
   `K_{2,4}`, `K_{2,5}`); cực tiểu theo cyclomatic number tăng đơn điệu
   trong census. Đồ thị đơn ở quy mô này cách xa đẳng thức: đẳng thức
   cần cạnh song song.
2. **Họ đóng**: `K_{2,k}`: `A = 2·3^k − 2^k`, `D = 2^k − 2`,
   `B = k·2^{k−1}`; bowtie `k` tam giác chung đỉnh tỉ số đúng `(4/3)^k`;
   chu trình `(2^n−2, 2, n)`; bánh xe `A = D` (đối ngẫu phẳng);
   `K5` tỉ số `13056/3125`, `K6` `775/81`, Petersen `5004/625`,
   lưới 3×3 `15587/3072`, theta(1,2,3) `252/121`.
3. **Đa đồ thị**: census 7 + 91 + 416 đồ thị không vi phạm, cực tiểu
   đúng 1 và đẳng thức **chỉ** ở cây nhân đôi cạnh (mọi cạnh cây nhân
   đôi: `A = D = B = 2^{n−1}`; nhân ba tỉ số `64/27`, nhân bốn `343/64`).
   `max (B²/(AD))^{1/ex} = 1` trong census so hệ số `15/14 ≈ 1,0714`
   của abstract: ở quy mô nhỏ hệ số này là độ chùng của chứng minh.
4. **Subdivision**: `D` bất biến khi chia nhỏ cạnh; cạnh thường thay
   bằng đường dài `L` phân nhánh `A: (2^L−1)A_del + A_con`,
   `D: D_del + D_con`, `B: L·B_del + B_con` (cầu dài `L`: `2^L/0/1`;
   vòng lặp dài `L`: `(2^L−2)/2/L`). Census subdivision `L = 2,3,4`:
   cực tiểu `49/16, ≈11,39, 2047/36` (n=3) và `≈4,41, ≈28,85, ≈383,23`
   (n=4) — full 2-subdivision (`L = 3`) cách xa chặt vì `A` tăng hàm mũ
   theo `L` còn `B` chỉ tuyến tính. Bundle `k` đường dài `L`: đẳng thức
   chỉ tại `k=2, L=1` (cạnh đôi).
5. **Deletion–contraction kẹt đúng chỗ abstract nói**: `1628/6877` cạnh
   census (23,7%) kẹt (`D(G−e) = 0` hoặc `A(G/e) = 0`), 20 đồ thị kẹt ở
   mọi cạnh (tam giác, `C4`, bowtie, `K_{2,3}`, …); ngoài chỗ kẹt,
   `B²/(AD) ≤ max` của hai phía xoá/co với 0 vi phạm — bước
   Cauchy–Schwarz của quy nạp đúng exact ở quy mô census.
6. **Bậc kỳ vọng cây khung**: tổng đúng `2n−2` trên 577/577 đồ thị;
   chỉ `119/577` có mọi bậc kỳ vọng `≤ 2`; bậc kỳ vọng tối thiểu lớn
   nhất là `12/7` (đồ thị 4-regular n=7). Đồ thị tỉ số thấp có bậc kỳ
   vọng lệch hẳn (bowtie: `8/3` tại đỉnh chung, `4/3` còn lại).
7. **Ngẫu nhiên + tìm kiếm cục bộ**: đồ thị không cầu ngẫu nhiên
   n=10/12 tỉ số trung vị `≈6,23/9,50`; lật cạnh từ `K_{2,n−2}` tại
   n=8,9,10 không cải thiện được — `K_{2,n−2}` là cực tiểu cục bộ và
   ứng viên cực trị theo `n` từ n=6 trở đi trong census.
8. **Ablation**: có cầu thì `D = 0`, có vòng lặp thì `A = 0` (tỉ số 0);
   rời nhau tỉ số nhân tính (hai tam giác rời: `(4/3)² = 16/9`), thêm
   đỉnh cô lập không đổi tỉ số.

## Chạy

```bash
python3 -m unittest discover -s tests   # 18 test
python3 -m benchmarks.bench             # 10 bảng, khoảng 8 giây
```

Thư viện chuẩn thuần, số nguyên/`Fraction` exact toàn bộ.

## Hướng tiếp theo

- Đọc toàn văn đối chiếu chứng chỉ sao/discharging `1/80` và định nghĩa
  `S(H)`; census n=8 (12.346 đồ thị không đẳng cấu) bằng canonical
  augmentation nhanh hơn; săn phản ví dụ đa đồ thị lớn hơn cho hệ số
  `(15/14)^{ex}` (census hiện tại cho thấy chưa cần hệ số); đặc trưng
  đồ thị kẹt mọi cạnh; cận dưới tỉ số đồ thị đơn theo `n` quanh
  `K_{2,n−2}`.
