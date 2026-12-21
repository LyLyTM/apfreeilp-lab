# apfreeilp-lab

Phòng thí nghiệm chính xác quy mô nhỏ cho **tính tối ưu nhị phân trong
bài toán quy hoạch nguyên của tập không chứa cấp số cộng 3 số hạng**:
cực đại hoá `sum x_i` trên các số nguyên không âm với ràng buộc
`x_a + x_b + x_c <= 2` cho mọi cấp số cộng 3 số hạng phân biệt
`a, b, c` trong `[n]` — tức bỏ ràng buộc nhị phân `x_i in {0,1}` của
bài toán cỡ lớn nhất `A_3(n)` của tập không chứa cấp số cộng 3 số
hạng. Pal chứng minh trong *Binary Optimality in an Integer Linear
Programming Formulation of Three-Term Arithmetic Progression-Free Sets*
([arXiv:2612.30629v1](https://arxiv.org/abs/2612.30629v1), nộp
18/12/2026) rằng với mọi `n >= 9` mọi nghiệm tối ưu đều nhị phân, và
ngưỡng 9 là sắc.

Toàn bộ chỉ dùng thư viện chuẩn Python; bài toán nguyên giải bằng
branch-and-bound với bound khoảng đã chứng minh, nới lỏng LP giải bằng
simplex hai pha trên `Fraction` kèm chứng chỉ nguyên thuỷ/đối ngẫu kiểm
chứng chính xác tuyệt đối (float chỉ ở Monte Carlo có seed ghi rõ).
Repo này **không** tái lập chứng minh cho mọi `n`; nó chứng nhận các
trường hợp nhỏ bằng liệt kê đầy đủ, kiểm toán từng lemma của chứng
minh, đo khe phi nhị phân, giải chính xác nới lỏng LP, và khám phá các
bản tương tự `k = 4, 5` mà bài báo không xét.

## Phạm vi đọc bài báo

Đã đọc abstract và toàn văn HTML Mục 1–4 + kết luận: công thức
`L_n^(k)` (1), Định lý 1 (ngưỡng `n >= 9` sắc), Lemma 2 (một tọa độ
bằng 2 giết gần hết các tọa độ còn lại, phần sống sót là cấp số cộng
công sai 2 với `q <= floor((n+2)/4)` vị trí), Lemma 3 (`Z(r) <= 4` với
`3 <= r <= 8`), Lemma 4 (`A_3(3q) >= 2 A_3(q)`), và chứng minh quy nạp
mạnh ba trường hợp theo `q`. Các kết quả về `k = 4, 5`, LP, trọng số và
tính dư của ràng buộc dưới đây là khám phá riêng của repo, không có
trong bài báo.

## Cài đặt và chạy

```bash
python3 -m unittest discover -s tests          # 29 test, ~4 giây
python3 benchmarks/bench_apfreeilp.py          # 15 bảng, ~68 giây
```

Không cần cài đặt; import trực tiếp `apfreeilp_lab.core`.

## Phát hiện chính (chính xác tuyệt đối trừ khi ghi khác)

- **Chứng nhận ngưỡng bằng liệt kê đầy đủ tới `n = 32`**: `Z(n) =
  A_3(n)` và mọi nghiệm tối ưu đều nhị phân với `9 <= n <= 32`
  (`A_3` chạy 5, 5, 6, 6, 7, 8, ..., 13). Dưới ngưỡng: `n = 4` nghiệm
  tối ưu duy nhất là phi nhị phân `(2,0,0,2)` với `Z = 4 > A_3 = 3`;
  `n = 8` có 34 nghiệm tối ưu, 9 trong số đó phi nhị phân (gồm chứng
  nhân sắc `(2,0,0,0,0,0,0,2)` của bài báo). Branch-and-bound đối chiếu
  vét cạn `{0,1,2}^n` tại `n <= 9` trùng tuyệt đối.
- **Khe phi nhị phân lớn dần, không chỉ chạm 0**: tổng tốt nhất của
  vector khả thi phi nhị phân chững ở 4 (`n = 9..13`), 5
  (`n = 14..17`) rồi 6 (`n = 18..32`), trong khi `A_3(n)` tăng tới
  13 — khe `Z - NB` đạt 7 tại `n = 32`. Một tọa độ bằng 2 tự nó đã
  thua xa tối ưu, đúng cơ chế Lemma 2 nhưng mạnh hơn nhiều so với nhu
  cầu của chứng minh.
- **Kiểm toán chứng minh**: bound quy nạp `2 + Z(q_max)` (hoặc 4 khi
  `q_max <= 3`) trùng đúng tổng phi nhị phân tốt nhất tại mọi
  `n = 9..32` trừ `n = 14..17` (lỏng đúng 1); slack so với `A_3(n)`
  tăng 1 → 7. Lemma 4 chặt tại `q = 1, 2, 4, 5`, lỏng 1–2 tại
  `q = 3, 6..10`. Vị trí sống sót sau `x_ell = 2` đúng dạng cấp số
  cộng công sai 2 và `q <= floor((n+2)/4)` ở nửa trái; tọa độ giữa
  (`ell = 5` tại `n = 9`, `ell = 16, 17` tại `n = 32`) giết mọi tọa
  độ khác, tổng tối đa đúng 2.
- **Nới lỏng LP có dạng đóng từ `n = 7`**: giá trị LP chính xác bằng
  `2n/3` với mọi `7 <= n <= 32` (nghiệm `x_i = 2/3` mọi `i` từ
  `n = 8`), và thêm trần nhị phân `x_i <= 1` **không đổi giá trị** từ
  `n = 7` trở đi — hai nới lỏng chỉ khác nhau tại `n = 4` (4 so với
  3). Tỉ số nguyên `LP / A_3(n)` tăng từ `6/5` (`n = 9`) tới `64/39`
  (`n = 32`): LP yếu dần đúng lúc bài toán nguyên trở nên nhị phân.
  Chứng chỉ đối ngẫu có support tối đa `n` ràng buộc cấp số cộng.
- **`k = 4`: tính tối ưu nhị phân không đơn điệu theo `n`.** Mọi
  nghiệm tối ưu đều nhị phân tại `n = 17` và `n = 21`, nhưng nghiệm
  tối ưu phi nhị phân **quay lại** tại `n = 18, 19, 20, 22`
  (`NB = Z = A_4`, số nghiệm tối ưu vượt số nghiệm nhị phân tối ưu,
  ví dụ 218 so với 210 tại `n = 22`); từ `n = 23..28` khe phi nhị phân
  mở lại 1–2. Giá trị cũng lệch: `Z = 9 > A_4 = 8` tại `n = 11, 12`.
  Không có ngưỡng kiểu `n >= 9` đơn giản ở quy mô này.
- **`k = 5`: lệch giá trị kéo dài.** `Z > A_5` tại `n = 6..13` và
  `16..23` (chênh tới 3, ví dụ `Z = 16, A_5 = 13` tại `n = 16`), hai
  giá trị gặp nhau tại `n = 24` nhưng nghiệm phi nhị phân vẫn tối ưu
  (120 nghiệm, chỉ 40 nhị phân). LP của `k = 4, 5` có cao nguyên
  (6/9 và 8/12/16) rồi chạm dạng `(k-1)n/k` tại `n = 13` (`k = 4`)
  và `n = 21` (`k = 5`), trần `x_i <= 1` bắt kịp đúng tại các điểm đó.
- **Trọng số phá vỡ tính nhị phân ngay cả khi `n >= 9`.** Trọng số đầu
  mút `w_1 = w_n = t`: tại `n = 12`, `t = 2` đã cho nghiệm tối ưu phi
  nhị phân hòa, `t = 5/2` thắng hẳn (10 so với 9 của nhị phân); tại
  `n = 9` không `t` nào tới 4 làm được vì hai đầu mút cùng cấp số cộng
  `(1,5,9)`. Mục tiêu nghịch đảo `sum x_i / i`: phi nhị phân thắng tại
  `n = 9..14` và quay lại thắng tại `n = 18` sau khi nhị phân thắng
  `n = 15..17` — tính nhị phân phụ thuộc mục tiêu, không chỉ ràng buộc.
- **Hầu hết ràng buộc là dư đối với giá trị**: tại `n = 9` chỉ 3/16
  ràng buộc cấp số cộng là thiết yếu (bỏ một ràng buộc thiết yếu làm
  `Z` tăng 5 → 6; cả ba đều có công sai 3), tại `n = 12` là 4/30.
  Cấu trúc mặt tối ưu: `n = 14` nghiệm tối ưu duy nhất
  `{1,2,4,5,10,11,13,14}`; `n = 20, 24` đúng 2 nghiệm là ảnh phản xạ
  của nhau; tọa độ giữa bị ép 0 tại `n = 9, 11, 13, 17, 21`.
- **Xây dựng cổ điển hụt dần**: greedy đạt `A_3(n)` tới `n = 19` trừ
  `n = 9`, rồi hụt 1–3; tập tam phân Stanley hụt từ `n = 14`
  (7 so với 8) và còn 11 so với 13 tại `n = 32`. Số vector khả thi
  tăng ~1,47 lần mỗi `n` (21.205 tại `n = 20`); random greedy
  (Monte Carlo, seed cố định) đạt trung bình 9,96 tại `n = 32` so với
  tối ưu 13, nhưng vẫn chạm 13 trong 2.000 lần thử.

## English summary

Exact small-scale laboratory for Pal's binary-optimality theorem
(arXiv:2612.30629v1): dropping the binary restriction in the ILP for
three-term-progression-free sets changes nothing once `n >= 9`. We
certify this by complete enumeration up to `n = 32`, show the best
nonbinary feasible total stalls at 6 while `A_3(32) = 13` (gap 7),
audit every lemma of the proof (its induction bound is exact except
for `n = 14..17`, where it is loose by 1), solve the LP relaxation
exactly (`2n/3` for `n >= 7`, unchanged by adding the cap `x_i <= 1`),
and explore `k = 4, 5`, where binary optimality fails non-monotonically
(nonbinary optima return at `k = 4`, `n = 18..22` after vanishing at
`n = 17`) and weighted objectives break it even for `k = 3`, `n >= 9`.
Standard library only; 29 tests, 15 benchmark tables.

## 中文摘要

针对 Pal 的二元最优性定理（arXiv:2612.30629v1）的精确小规模实验：
在三项等差数列自由集的整数规划中去掉二元限制后，当 `n >= 9` 时最优
解不变。我们用完全枚举验证至 `n = 32`，发现最佳非二元可行总和停滞
在 6，而 `A_3(32) = 13`（差距 7）；逐条审计证明的引理；精确求解 LP
松弛（`n >= 7` 时为 `2n/3`，加上限 `x_i <= 1` 不改变其值）；并探索
`k = 4, 5` 的情形，其中二元最优性非单调地失效。仅用标准库；
29 个测试，15 张基准表。
