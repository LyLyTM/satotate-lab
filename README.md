# satotate-lab

Phân phối Sato-Tate dọc (vertical) của đường cong elliptic
`y^2 = x^3 + A x + B`: census exact của `a_p` trên họ đầy đủ modulo `p`
và trên các họ chiều cao (hộp, naive height), hàm bất đối xứng hai
đuôi, và đối chiếu định tính với hình phổ quát `Psi` của bài báo.
Mọi quyết định census đều exact (`Fraction`, so sánh `a_p^2` với
`4 p u^2`), thư viện chuẩn thuần.

**English summary.** Exact vertical Sato-Tate census for
`y^2 = x^3 + A x + B`, `t = a_p / (2 sqrt(p))`. Over the complete
residue family `(A, B) in F_p^2` the distribution is *exactly*
symmetric (quadratic twists pair `a_p` with `-a_p`), with closed-form
moments `E[a_p^2] = (p^2-1)/p`, `E[a_p^4] = (2p^3-3p-1)/p`,
`E[a_p^6] = (5p^4-9p^2-5p-1)/p`, approaching the Sato-Tate moments
`1/4, 1/8, 5/64` from below; KS distance to Sato-Tate is
`~0.35/sqrt(p)`, dominated by the `a_p = 0` atom whose mass is an
irregular multiple of `p-1` (ratio to `1/(pi sqrt(p))` ranges
0.52–2.61 for `p <= 113`). Height truncation is what creates bias:
in a box `|A|, |B| <= H` the tail asymmetry reaches `A(0) = -0.135`
(`p = 37, H = 10`), but for `p = 3 mod 4` every `B`-symmetric family
cancels *exactly* (the twist by `-1` is `(A, -B)`), so unweighted
bias lives only at `p = 1 mod 4`. The normalised asymmetry shape
`A(t)/A(0)` decays faster than, and noisily around, the paper's
universal shape `(1-t^2)^(3/2)` at these sizes; naive-height ordering
and sixth-power-free deduplication barely move the bias. Standard
library only.

## Nguồn và phạm vi

- Bài báo: Keunyoung Jeong, Gyeongwon Oh, Minseog Yang, *Lower-order
  bias in the vertical Sato-Tate distribution and murmurtaions* [sic],
  arXiv:2612.40794 (nộp 24/12/2026),
  https://arxiv.org/abs/2612.40794.
- Lab chỉ đọc abstract. Bài báo phỏng đoán phân phối Sato-Tate dọc có
  trọng số root number hội tụ về Sato-Tate cổ điển, hàm bất đối xứng
  hai đuôi chia hàm murmuration hội tụ về hình phổ quát
  `Psi(t) = -(8/(3pi))(1-t^2)^(3/2)`, cùng hình ở bản không trọng số,
  kèm định lý Sato-Tate dọc theo chiều cao (khẳng định tác giả).
- Lab **không** tính root number, **không** tái lập phỏng đoán/định lý
  và không kiểm chứng hội tụ. Lab tự hình thức hoá bản không trọng số
  ở cỡ hữu hạn: `a_p = -sum_x chi(x^3 + A x + B)` exact cho `p >= 5`
  giảm tốt (`4A^3 + 27B^2 != 0 mod p`), census đầy đủ `F_p^2`, họ hộp
  `|A|,|B| <= H`, họ naive height `max(|A|^3,|B|^2) <= X`, bản khử
  trùng sixth-power-free, hàm bất đối xứng
  `A(u) = P(t > u) - P(t < -u)` với `u` hữu tỉ.

## Phát hiện chính (số liệu từ `benchmarks/bench.py`)

- **Họ đầy đủ đối xứng exact, mô-men có dạng đóng.** Census
  `p(p-1)` cặp tốt: phân phối `a_p` đối xứng tuyệt đối mọi `p` đã
  kiểm (xoắn bậc hai `(d^2 A, d^3 B)` với `d` không chính phương ghép
  `a_p` với `-a_p`), bất đối xứng bằng 0 ở mọi ngưỡng.
  `E[a_p^2] = (p^2-1)/p`, `E[a_p^4] = (2p^3-3p-1)/p`,
  `E[a_p^6] = (5p^4-9p^2-5p-1)/p` khớp census mọi nguyên tố
  `5 <= p <= 79` (test), nên `E[t^2] = (1-p^-2)/4`,
  `E[t^4], E[t^6]` tiến về `1/8, 5/64` từ phía dưới
  (tại `p = 101`: 0,249975 / 0,124982 / 0,078111).
- **Khoảng cách KS ~ `0,35/sqrt(p)`, nguyên tử `a_p = 0` chi phối.**
  KS tới Sato-Tate: 0,0693 (p=13) → 0,0258 (p=211),
  `KS*sqrt(p)` trong 0,25–0,38. Bin nửa mở rộng 0,2 đối xứng trừ cặp
  trung tâm: toàn bộ nguyên tử `a_p = 0` rơi vào `[0, 0,2)`.
  `#(a_p=0)` luôn là bội của `p-1` nhưng hệ số bất thường
  (1 tại p=37, 7 tại p=71 và 101); `P(a_p=0)` so mốc trơn
  `1/(pi sqrt(p))` tỉ lệ 0,52–2,61 ở `p <= 113` — không có công thức
  trơn theo `p` ở cỡ này (gợi ý liên hệ số lớp, lab không chứng minh).
- **Cắt cụt chiều cao mới sinh bất đối xứng.** Hộp `H = 10`:
  `A(0) = -0,135` (p=37), `-0,085` (p=29), `-0,065` (p=101),
  `mean_t` tới `-0,043` (p=53). Đối tác xoắn của một đường cong trong
  hộp chỉ nằm lại trong hộp ở ~3,2% trường hợp (p=37/53, H=10) — phần
  không ghép cặp được là nơi bias sống. Hộp `H = (p-1)/2` là hệ thặng
  dư đầy đủ nên bias bằng 0 exact.
- **`p = 3 mod 4` triệt tiêu exact.** Xoắn bởi `d = -1` là
  `(A, -B)` và nhân `a_p` với `chi(-1) = -1`, nên mọi họ đối xứng
  theo `B` (hộp, naive height, khử trùng) có trung bình và bất đối
  xứng bằng 0 tuyệt đối tại `p = 3 mod 4` (kiểm 23 nguyên tố
  `<= 200`, ba cỡ hộp, 0 ngoại lệ). Bias không trọng số chỉ tồn tại
  ở `p = 1 mod 4` — đây là lý do trọng số root number trong bài báo
  là thiết yếu, không phải trang trí.
- **Hình dạng chưa phải `Psi` ở cỡ này.** `A(t)/A(0)` tại
  t = 0, 1/8, ..., 1 cho (p=37, H=10):
  1, 0,72, 0,35, 0,24, 0,03, -0,10, -0,14, 0,07, 0 — giảm nhanh hơn
  nhiều và đổi dấu, trong khi `(1-t^2)^(3/2)` cho
  1, 0,98, 0,91, 0,80, 0,65, 0,48, 0,29, 0,11, 0. Các ca khác
  (p=53/101, H=10) lại vượt 1 ở t nhỏ (tới 1,82). Dấu của `A(0)`
  phần lớn âm như `Psi` nhưng không luôn (H=5, p=53: `A(0) = +0,102`
  trong khi `A(1/2) = -0,085`). Lab ghi nhận trung thực: chưa thấy
  hình phổ quát ở họ nhỏ này, không khẳng định gì về giới hạn.
- **Thứ tự hoá và khử trùng ít ảnh hưởng.** Naive height
  `X = 10^5` (58.869 cặp): `|mean_t| <= 0,0006` mọi p đã kiểm;
  khử trùng sixth-power-free (58.869 → 58.824 cặp) đổi `mean_t` ở
  chữ số thứ tư. Bias lớn chỉ ở họ nhỏ so với `p`: cố định H=10,
  `mean_t` âm sâu nhất quanh p=29–101 rồi đổi dấu tại p=197;
  cố định p=37, `mean_t` đi từ -0,132 (H=3) về -0,0004 (H=200)
  nhưng không đơn điệu (H=20 dương +0,0098).
- **Đường CM và điểm kỳ dị.** `A = 0`: `a_p = 0` toàn bộ khi
  `p = 2 mod 3`; `B = 0`: `a_p = 0` toàn bộ khi `p = 3 mod 4`;
  ngoài các lớp đó `|a_p|` chỉ nhận 2–3 giá trị. Tham số kỳ dị đúng
  `p` cặp, tổng ký tự nhận `{-1: (p-1)/2, 0: 1, 1: (p-1)/2}` —
  loại hay giữ chúng không sinh bất đối xứng.

## Cấu trúc

- `satotate/core.py`: `a_p` exact bằng tổng ký tự, census đầy đủ/kỳ
  dị, họ hộp/naive/khử trùng, mô-men và bất đối xứng `Fraction`,
  bin exact, xoắn bậc hai, Sato-Tate CDF/mô-men, `Psi`, KS.
- `benchmarks/bench.py`: 10 bảng (mô-men, bin, nguyên tử 0, bias hộp,
  triệt tiêu `p = 3 mod 4`, hình dạng so `Psi`, thứ tự hoá/khử trùng,
  CM/kỳ dị, ghép cặp xoắn, thang bias).
- `tests/test_satotate.py`: 21 test exact (đường cong đã biết, đếm
  điểm brute-force, công thức mô-men, đối xứng, xoắn, triệt tiêu
  mod 4, CM, kỳ dị).

Chạy:

```bash
python3 -m unittest discover -s tests   # 21 test, ~2 giây
python3 -m benchmarks.bench             # 10 bảng, ~13 giây
```

## Việc tiếp theo (v0.2)

Đọc toàn văn để đối chiếu định nghĩa hàm bất đối xứng/murmuration và
thứ tự conductor gốc; trọng số root number cho đường cong nhỏ (công
thức qua thừa số địa phương) để kiểm tra triệt tiêu mod 4 bị phá vỡ
thế nào; họ lớn hơn bằng đếm điểm nhanh (BSGS/Schoof rút gọn) để
tiến gần chế độ `p` nhỏ so với họ; công thức `#(a_p=0)/(p-1)` theo
số lớp Hurwitz; mô-men bậc 8 dạng đóng.

## Giấy phép

MIT.
