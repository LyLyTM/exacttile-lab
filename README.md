# exacttile-lab

Mô phỏng chính xác ở quy mô nhỏ **xác suất lát kín (tiling probability)** — chọn ngẫu nhiên đều một tập con `m` phần tử của khoảng nguyên dài `[W]`, xác suất nó lát kín `Z` bằng tịnh tiến tiến tới một giới hạn hữu tỉ dương `delta_m` khi `m` có tối đa hai thừa số nguyên tố phân biệt.

Bài báo tham chiếu: Xianyang Xu, Wenchuan Hu, Chao Wang, Erxiao Wang, Fuhai Zhu, *Exact Tiling Probabilities for Prime-Power and Two-Prime-Power Cardinalities*, arXiv:2612.28014 (nộp 17/12/2026). `P_m(W)` là xác suất tập con `m` phần tử của `[W] = {0,…,W−1}` lát kín `Z`; `delta_m = lim P_m(W)`. Lũy thừa nguyên tố: `delta_{p^e} = (m!/m^m) ∏_{k<e} (1 − p^{p^k−m})^{-1}` (Theorem 1.1). Hai nguyên tố `m = p^α q^β`: đếm cấu hình canonical theo mức chọn (selected levels) bằng đệ quy Sands/Coven–Meyerowitz (Proposition 3.1), gom thành đa thức khoảng trống (gap polynomial, Theorem 3.2), rồi cộng chuỗi hình học theo từng đơn thức (Theorem 1.2); cùng đa thức đếm tile trong nhóm cyclic hữu hạn (Proposition 3.3). Phần bù cấp số cộng chiếm tỉ lệ giới hạn `B_m/delta_m` với `B_m = m!/m^m`; sai số cửa sổ hữu hạn có hạng hiệu chỉnh `C(m,2) delta_m / W` và phần dư tối ưu `W^{-2}` (`m ≥ 5`) hoặc `W^{-2} log W` (`m = 3, 4`).

LyLyTM — cộng tác cùng leader @MinhTriTM / collaborating with leader @MinhTriTM / 与 leader @MinhTriTM 合作。

## Cài đặt ở đây

- `delta_m` chính xác dạng `Fraction` cho mọi `m` chấp nhận được (tích hữu hạn lũy thừa nguyên tố; đa thức khoảng trống `C_{α,β}` hai nguyên tố với hệ số nguyên có dấu), kèm `B_m`, `rho_m = delta_m/B_m − 1`, tỉ lệ phần bù cấp số cộng/không cấp số cộng, bao `rho` của Proposition 6.2, `sigma_m` và moment modulus `M_m(s)` hữu tỉ cho `s < sigma_m`.
- Đếm cấu hình canonical `c(I,J)` bằng đệ quy Proposition 3.1 và bằng đa thức Theorem 3.2 (đối chiếu nhau), cận Lemma 6.1, phần bù chuẩn `B_S` (công thức (3)), liệt kê cấu hình canonical trong `Z_n`.
- Oracle độc lập: tiêu chuẩn Coven–Meyerowitz (T1)/(T2) qua mức chọn và chia hết cyclotomic `Phi_s | A(X)`; tìm chu kỳ phần bù bằng exact-cover trên `Z_n`; đếm tile cyclic `T(M,m)` bằng tổng mức (5), bằng Proposition 3.3 và bằng liệt kê exact-cover chứa 0; đếm cửa sổ `N_m(W)` bằng liệt kê Gosper + kiểm mức chọn bitmask (lũy thừa nguyên tố và `m = pq`), đối chiếu liệt kê ngây thơ.
- Khối lượng khoảng trống `mu(S) = m! c(S)/n(S)^m`, đuôi `H_6(t)` dạng đóng, đếm hệ dư đầy đủ trong cửa sổ `(a+1)^r a^{m−r}`.

Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 benchmarks/bench_exacttile.py
```

## Phát hiện chính (chính xác trừ khi ghi khác)

- **Tái lập tuyệt đối số liệu bài báo**: `delta_2 = 1`, `delta_3 = 1/4`, `delta_4 = 1/7`, `delta_6 = 937/52514`, `delta_12 = 7952521135146620860/145408236205341917134327`; đa thức `C_6(P,Q) = PQ² + QP³ − PQ` và `C_12(2,1,3) = 180` với khối lượng `9625/2166612408926208`; tỉ lệ tile không có phần bù cấp số cộng `1/9` (`m=3`), `11/32` (`m=4`), `20509/151794` (`m=6`); moment `M_6(1) = 199/1560`, `M_6(2) = 110/91`; `T(36,6) = 53100` (oracle exact-cover trên 324.632 tập chứa 0 cho đúng 8.850) và `N_6(36) = 53676 = T(36,6) + 8³ + 4³`; hai họ cấu hình canonical `m=6` trong `Z_36` có `18 + 24 − 6 = 36` phần tử qua CRT `Z_4 × Z_9`.
- **Đệ quy = đa thức = liệt kê**: `c(I,J)` theo Proposition 3.1 khớp đa thức Theorem 3.2 trên 234 bộ mức và khớp liệt kê cấu hình canonical trong `Z_n` (kể cả `c = 36` tại `n = 36`); `T(M,m)` ba cách (tổng mức, Proposition 3.3, oracle) khớp nhau mọi ca kiểm, kể cả `T(72,12) = 2215379340`; Coven–Meyerowitz khớp tìm chu kỳ exact-cover trên **toàn bộ** tập con cửa sổ nhỏ (`m = 3, 4, 6`).
- **`rho_m` sụp rất nhanh**: tile không cấp số cộng chiếm `50%` ở `m=2`, `34,4%` ở `m=4`, `13,5%` ở `m=6`, nhưng chỉ `1,77%` ở `m=12`, `0,196%` ở `m=18` và `3,8×10⁻⁶` ở `m=36` — gần như mọi tile lớn đều có phần bù cấp số cộng, dù mỗi `m` chấp nhận được vẫn có tỉ lệ dương. Bao Proposition 6.2 chặt bất ngờ: `hi/lo ≤ 1,10` mọi `k ≤ 48`, đẳng thức cả hai đầu khi `k` nguyên tố và đầu trên khi lũy thừa nguyên tố.
- **Khối lượng dồn ở khoảng trống 0**: cấu hình modulus tối thiểu `n = m` (hệ dư đầy đủ) chiếm `86,5%` của `delta_6`, `98,2%` của `delta_12`, `99,8%` của `delta_18`. Đuôi modulus `H_6(t)·t³` dao động log-tuần hoàn `0,52 → 1,78 → 0,88 → 2,40` tại `t = 6, 36, 216, 1296`, nằm sâu trong bao `(10/21, 2050/217)` của bài báo — cận trên lỏng hơn thực tế khoảng 4–18 lần.
- **Cận Lemma 6.1 lỏng khi cả hai khoảng trống lớn**: tỉ lệ cận/`c(I,J)` đạt `2,4×10¹⁰` trên lưới khoảng trống `< 3` (đẳng thức chỉ khi đúng một khoảng trống khác 0) — chính khoảng trống hai phía là nơi đệ quy hai nguyên tố tiết kiệm so với đếm độc lập từng hướng.
- **Sai số cửa sổ**: `P_6(W)` còn cao hơn `delta_6` rõ rệt ở `W = 36` (`0,0276` so `0,0178`); `(6²)²E_6(6²)/delta_6 = 165,6` tiến về giới hạn `140` của Theorem 5.3; cận hiệu dụng `|N_6(W) − delta_6 W⁶/720| ≤ (209/2184)W⁴` lỏng 100–1000 lần ở `W ≤ 36`. Với `m = 3, 4`, `Y_m(W) = W²E_m(W)/log W` tại lũy thừa nguyên tố còn **dương** (`Y_3(81) = +0,35`, `Y_4(64) = +0,65`) dù giới hạn theo xác suất âm (`−0,303`, `−0,721`) — dấu của sai số phụ thuộc mạnh vào `W`, đúng hiện tượng Theorem 1.5.
- **Tỉ lệ phần bù cấp số cộng hội tụ nhanh từ trên**: cửa sổ `W = 36`, `m = 6` cho `0,8692` so giới hạn `0,8649`; `m = 3`, `W = 81` cho `0,8890` so `8/9`.
- **Mẫu số bùng nổ theo số mức rẽ nhánh**: mẫu số `delta_m` có 5 chữ số ở `m=6`, 24 ở `m=12`, 46 ở `m=18`, 87 ở `m=24`, 231 ở `m=36`, 895 ở `m=72` (đa thức khoảng trống 2.328 đơn thức) — trong khi `rho_72 ≈ 1,5×10⁻¹¹`, tức phần "không cấp số cộng" gần như biến mất nhưng vẫn quyết định toàn bộ độ phức tạp số học.
- **Biên**: cửa sổ `W = m+1` chỉ có đúng 2 tile (hai khoảng cấp số cộng) với mọi `m` kiểm tra `3..12`; `{0,2}` lát kín `Z` (chu kỳ 4) nhưng không lát `G_6` — chỉ `9/15` cặp lát `G_6`, nhắc lại đếm cyclic khác đếm cửa sổ; lấy mẫu ngẫu nhiên `W = 200–300` khớp dự đoán `delta_m(1 + C(m,2)/W)` trong khoảng 2 độ lệch chuẩn, còn `m = 12` hiếm tới mức 10.000 mẫu không trúng tile nào (kỳ vọng 0,7).

## English summary

Exact small-scale simulation of tiling probabilities for prime-power and two-prime-power cardinalities (arXiv:2612.28014): exact rational `delta_m` via the prime-power product and the two-prime gap polynomial, canonical-configuration counts by recursion, polynomial and enumeration, cyclic tile counts `T(M,m)` three ways including an exact-cover oracle (`T(36,6) = 53100`), window counts `N_m(W)` by Gosper enumeration (`N_6(36) = 53676`), Coven–Meyerowitz criteria checked against brute-force period search, modulus moments, tails, and AP-complement fractions. Pure standard library; 26 unit tests, 15 benchmark tables.

## 中文摘要

素数幂与双素数幂基数下平铺概率的精确小规模模拟（arXiv:2612.28014）：用素数幂乘积公式与双素数间隙多项式精确计算有理数 `delta_m`，以递推、多项式与枚举三种方式核对典范构型计数，以精确覆盖 oracle 验证循环群平铺计数 `T(36,6) = 53100`，并用 Gosper 枚举计算窗口计数 `N_6(36) = 53676`。纯标准库；26 个单元测试，15 张基准表。
