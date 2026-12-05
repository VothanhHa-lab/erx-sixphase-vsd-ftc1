# Bộ mô phỏng Simulink (MATLAB R2024a) cho bài báo ERX — chẩn đoán hở khóa và vận hành chịu lỗi IPMSM 6 pha bất đối xứng bằng VSD

Mô hình: IPMSM 6 pha bất đối xứng (VSD, d–q + z), tham số **hiệu chỉnh từ JMAG** (ψf = 0,1352 Wb, Ld = 0,512 mH, Lq = 0,652 mH, Tmax = 314,3 N·m), **DC-link 360 V**, điều khiển PI-GA có dự trữ điện áp mặt phẳng z (0,1·umax) và vòng suy giảm từ thông giới hạn tại −ψf/Ld.
Chỉ cần **MATLAB + Simulink**, không cần Simscape.

Bộ gồm hai mô hình:

| Mô hình | Nghịch lưu | Dùng cho | Đối chiếu |
|---|---|---|---|
| Chẩn đoán (`build_erx_model`, `run_erx_campaign`) | lý tưởng (dead-time, diode kẹp) | phát hiện + định vị C/V | hàng "Ideal" của bảng 8 (tab:ext) |
| Chịu lỗi (`build_erx_ftc_model`, `run_ftc_campaign`) | mở rộng: sụt áp linh kiện, dẫn gián đoạn, cô lập nhánh | toàn chuỗi lỗi → phát hiện → định vị → cô lập → điều khiển sau lỗi (PI + PR) | bảng 11 (tab:ftc) và mô hình chính của bài |

## 1. Chiến dịch chẩn đoán
```matlab
run_erx_campaign
```
Script dựng `erx_sixphase.slx`, hiệu chỉnh ngưỡng γ trên tập huấn luyện, chạy tập test, off-grid, 3000 rpm/0,05 pu và 300 rpm/0,6 pu, chấm điểm end-to-end và gọi `compare_with_python` (bảng + hình so với `python_reference.json`).
Lưu ý: `python_reference.json` lấy từ hàng "Ideal" của bảng 8 (một realization ngẫu nhiên khác, pre-roll 80 ms giữ tốc độ); kết quả Simulink chỉ cần khớp **về thống kê** (γ ≈ 6,3 A, không báo động giả, cửa sổ một chu kỳ 100 %).

## 2. Chiến dịch chịu lỗi
```matlab
run_ftc_campaign
```
Bốn phương pháp (không FTC, chẩn đoán lý tưởng, kích hoạt bằng C, kích hoạt bằng V), kịch bản A (trong khả năng sau lỗi, có vòng tốc độ) và B (tải nặng, dynamometer). Mặc định: γ = 4,884 A, r_thr = 6,14°, m_thr = 14,0 V (mnorm = 0,0389), kr = 1500, ωc = 5, ramp 2 ms.

## 3. Chạy một trường hợp
```matlab
C = erx_case_params_ftc(2500, 0.75, 7, 1, 1, struct('method','V','speed_free',false));
R = erx_run_case_ftc(C, true);   % false = chạy vòng lặp MATLAB, không cần Simulink
plot(R.Te)
```

## Các file
| File | Nội dung |
|---|---|
| `erx_plant.m`, `erx_inverter.m`, `erx_controller.m` | khối máy điện, nghịch lưu lý tưởng, điều khiển (dự trữ z, FW) của mô hình chẩn đoán |
| `erx_case_params.m` | tham số một trường hợp; `fem=true` dùng bộ tham số tạm thời trước hiệu chỉnh (0,1169 Wb / 0,45 mH / 0,65 mH) cho plant |
| `erx_locate.m`, `erx_jz.m` | bộ phát hiện và hai bộ định vị (C, V) áp lên tín hiệu ghi được |
| `erx_power_plant.m` | nghịch lưu mở rộng + máy điện: sụt áp IGBT/diode, dẫn gián đoạn, nhánh thả nổi giải bằng pinv |
| `erx_controller_ftc.m` | điều khiển chịu lỗi: phát hiện, định vị (C đồng bộ chu kỳ / V cửa sổ 2,5 ms có cổng biên độ), kiểm tra hợp lý, cô lập nhánh, tham chiếu z sau lỗi ML/MT/SS, khâu cộng hưởng |
| `erx_case_params_ftc.m` | tham số một trường hợp chịu lỗi |
| `run_*`, `erx_summary.m`, `erx_correct.m`, `erx_ftc_metrics.m` | chạy chiến dịch, chấm điểm, chỉ tiêu |
| `compare_with_python.m`, `compare_ftc_with_python.m` | so sánh với Python |
| `gen_ftc_reference.py` | tạo lại `python_ftc_reference.json` từ mã Python của bài (`sim_ftc.py`) |

## Đã kiểm tra trước khi giao (GNU Octave, chế độ vòng lặp)
- **Mô hình chẩn đoán** so với `sim6.py` (nghịch lưu lý tưởng, 360 V, FW, dự trữ z), lỗi AU, 3000 rpm, 0,6 pu, không nhiễu: sai lệch dòng đo 4·10⁻¹³ A, điện áp z 6·10⁻¹² V.
- **Mô hình chịu lỗi** so với `sim_ftc.py` trên 4 trường hợp (`compare_ftc_with_python`): khóa quyết định, mẫu quyết định và nhánh cô lập trùng hoàn toàn; sai lệch mô-men lớn nhất 5·10⁻¹³, 4·10⁻¹³ và 1·10⁻¹² N·m ở ba trường hợp lỗi đơn (kể cả 2500 rpm/0,75 pu tải nặng); 0,40 N·m ở trường hợp lỗi kép + dừng an toàn, do làm tròn số ở khoảng thả nổi sau khi dừng.
- **Chưa chạy trên Simulink thật** (máy dựng không có MATLAB). Nếu `build_erx_model` hoặc `build_erx_ftc_model` báo lỗi, gửi lại nguyên văn thông báo; trong lúc chờ có thể đặt `use_simulink = false`.

## Gửi lại để đưa vào bài
`simulink_results.mat`, `simulink_vs_python.csv`, `fig_simulink_vs_python.pdf`, `simulink_*.csv` và kết quả `run_ftc_campaign`.

## 4. Tùy chọn mới (bản 12/2026)
Các tùy chọn sau thêm vào `erx_case_params_ftc` (mặc định giữ nguyên mô hình chính của bài):

| Tùy chọn | Ý nghĩa | Ví dụ |
|---|---|---|
| `harm`, `harm_ph` | biên độ (pu của sức điện động cơ bản) và pha của hài bậc 5, 7, 11, 13 | JMAG: `[0.117 0.118 0.133 0.094]`; pha để `NaN` là ngẫu nhiên |
| `sat` | hiệu chỉnh bão hòa bậc nhất theo tỉ số mô-men FEM/mô hình (1 đến 320 A, 0,50 ở 1 kA mỗi bộ dây) | `true` |
| `Lz`, `zscale`, `kr` | điện cảm mặt z (nhà máy và bộ định vị), hệ số nhân k_p,z và k_i,z, hệ số khâu cộng hưởng | L_z FEM: `0.075e-3`, `0.25`, `375` |
| `res_h`, `res_dq`, `lead` | khâu cộng hưởng ở 5ωe, 7ωe (mặt z) và 12ωe (trục d–q) sau tái cấu hình; góc bù trễ = lead·h·ωe·Ts | `[500 500]`, `500`, `1.5` |

Ví dụ, FTC với sức điện động có hài và khâu cộng hưởng sóng hài (ngưỡng và cổng hiệu chỉnh cho trường hợp có hài):
```matlab
o = struct('method','V','harm',[0.117 0.118 0.133 0.094],'gamma',39.32,'m_fast',0.279, ...
           'res_h',[500 500],'res_dq',500);
C = erx_case_params_ftc(2500, 0.4, 3, 1, 1, o);  R = erx_run_case_ftc(C, true);
```
Lưu ý: khâu 12ωe ổn định đến khoảng 4000 rpm; ở tốc độ cao hơn cần giảm `lead` hoặc tắt khâu này.

## 5. Kiểm chứng bản 12/2026 (GNU Octave, chế độ vòng lặp)
`compare_ftc_with_python` chạy 7 trường hợp so với `sim_ftc.py`. Khóa được chọn, mẫu quyết định và nhánh bị cô lập trùng hoàn toàn trong cả 7 trường hợp. Sai lệch mô-men lớn nhất:
- 4 trường hợp mô hình chính: 3·10⁻¹³ đến 1·10⁻¹² N·m, trừ ca lỗi kép + dừng an toàn (0,40 N·m, do làm tròn số ở khoảng thả nổi sau khi dừng);
- sức điện động có hài + khâu cộng hưởng 5/7/12ωe: 3·10⁻¹² N·m;
- bão hòa: 1·10⁻¹² N·m (trong 30 ms của ca kiểm tra, dòng chưa vượt 320 A nên hệ số bão hòa bằng 1);
- L_z theo FEM (0,075 mH, hệ số z nhân 0,25): 6·10⁻¹³ N·m.

**Chưa chạy trên MATLAB/Simulink thật.** Máy dựng bộ này không có MATLAB. Khi chạy lần đầu trên R2024a, nếu `build_erx_ftc_model` báo lỗi, gửi lại nguyên văn thông báo; trong lúc chờ có thể đặt `use_simulink = false` để chạy vòng lặp MATLAB thuần.
