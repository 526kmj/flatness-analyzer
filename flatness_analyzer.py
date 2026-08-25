"""
센서 기반 바닥 평활도 측정 알고리즘
KCS 41 46 01 기준 적용 | 캡스톤디자인2

[핵심 로직]
1. Z값 군집 분석으로 바닥 레이어 자동 탐지
2. 법선벡터 방향으로 벽체·천장 제거
3. 바닥 점군만 평활도·하자 분석
4. 돌출 하자 vs 벽체 오판 방지
"""

import sys
import platform
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use('Qt5Agg')
import matplotlib.pyplot as plt
if platform.system() == 'Windows':
    plt.rcParams['font.family'] = 'Malgun Gothic'
else:
    plt.rcParams['font.family'] = 'AppleGothic'
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['axes.unicode_minus'] = False
import matplotlib.patches as mpatches
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QPushButton, QLabel, QFileDialog, QTableWidget, QTableWidgetItem,
    QHeaderView, QSplitter, QGroupBox, QTextEdit, QTabWidget,
    QProgressBar, QDoubleSpinBox, QFormLayout, QMessageBox,
    QStatusBar, QCheckBox
)
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont, QColor

# ─────────────────────────────────────────────
#  판별 기준 상수 (KCS 41 46 01)
# ─────────────────────────────────────────────
THRESHOLD_OK     = 3.0   # mm: 정상 한계 (±3mm)
THRESHOLD_CRACK  = 0.04  # 곡률 변화 임계값
THRESHOLD_CONVEX = 3.0   # mm: 돌출 하자 양의 편차

COLOR_OK     = '#2ecc71'
COLOR_CRACK  = '#e67e22'
COLOR_CONVEX = '#e74c3c'
COLOR_WALL   = '#5566aa'   # 벽체 (참고용)
COLOR_BG     = '#1e1e2e'
COLOR_TEXT   = '#e0e0f0'


# ─────────────────────────────────────────────
#  핵심 알고리즘
# ─────────────────────────────────────────────
class FloorAnalyzer:
    def __init__(self, threshold_ok=THRESHOLD_OK,
                 threshold_crack=THRESHOLD_CRACK,
                 threshold_convex=THRESHOLD_CONVEX):
        self.threshold_ok      = threshold_ok
        self.threshold_crack   = threshold_crack
        self.threshold_convex  = threshold_convex
        self.results           = None
        self.plane_params      = None
        self.n_total           = 0
        self.n_wall_removed    = 0

    # ── STEP 1: 이상치 제거 (IQR)
    def remove_outliers(self, pts):
        z = pts[:, 2]
        q1, q3 = np.percentile(z, 25), np.percentile(z, 75)
        iqr = q3 - q1
        mask = (z >= q1 - 2.0 * iqr) & (z <= q3 + 2.0 * iqr)
        return pts[mask]

    # ── STEP 2: 바닥 레이어 자동 탐지 (Z값 분포 기반)
    # 원리: 바닥은 Z값이 좁은 범위에 밀집 → KDE로 최빈값 탐지
    def detect_floor_layer(self, pts, z_margin_m=0.05):
        z = pts[:, 2]
        # KDE로 Z값 분포에서 최빈값(바닥 높이) 탐지
        kde = gaussian_kde(z, bw_method=0.1)
        z_range = np.linspace(z.min(), z.max(), 500)
        density = kde(z_range)
        floor_z = z_range[np.argmax(density)]
        # 바닥 높이 ± margin 범위만 추출
        mask = np.abs(z - floor_z) <= z_margin_m
        return pts[mask], floor_z, mask

    # ── STEP 3: 법선벡터로 벽체 최종 제거
    # 원리: 바닥 법선벡터 = Z축(수직), 벽 법선벡터 = 수평
    def filter_by_normal(self, pts, angle_threshold=35.0):
        if len(pts) < 10:
            return pts, np.ones(len(pts), dtype=bool)
        tree = cKDTree(pts[:, :3])
        normals = np.zeros((len(pts), 3))
        for i, p in enumerate(pts):
            _, idx = tree.query(p, k=min(10, len(pts)))
            neighbors = pts[idx, :3]
            centroid = neighbors.mean(axis=0)
            cov = np.cov((neighbors - centroid).T)
            _, vecs = np.linalg.eigh(cov)
            normals[i] = vecs[:, 0]
        z_axis = np.array([0, 0, 1])
        cos_a = np.abs(np.dot(normals, z_axis))
        angle_deg = np.degrees(np.arccos(np.clip(cos_a, 0, 1)))
        mask = angle_deg < angle_threshold
        return pts[mask], mask

    # ── STEP 4: 최소 제곱법으로 가상 평면 생성
    def fit_plane(self, pts):
        x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
        A = np.c_[x, y, np.ones(len(x))]
        coeffs, _, _, _ = np.linalg.lstsq(A, z, rcond=None)
        return coeffs

    # ── STEP 5: 편차값 계산 (mm)
    def calc_deviation(self, pts, coeffs):
        a, b, c = coeffs
        z_pred = a * pts[:, 0] + b * pts[:, 1] + c
        return (pts[:, 2] - z_pred) * 1000

    # ── STEP 6: 곡률 계산 (크랙 추정용)
    def calc_curvature(self, pts, k=8):
        tree = cKDTree(pts[:, :3])
        curvatures = np.zeros(len(pts))
        for i, p in enumerate(pts):
            _, idx = tree.query(p, k=min(k + 1, len(pts)))
            neighbors = pts[idx[1:], :3]
            centroid = neighbors.mean(axis=0)
            cov = np.cov((neighbors - centroid).T)
            eigs = np.sort(np.abs(np.linalg.eigvalsh(cov)))
            curvatures[i] = eigs[0] / (eigs.sum() + 1e-10)
        return curvatures

    # ── STEP 7: 하자 등급 분류
    def classify(self, dev_mm, curvature):
        labels = np.full(len(dev_mm), 'ok', dtype=object)
        labels[dev_mm > self.threshold_convex] = 'convex'
        crack_mask = (
            (np.abs(dev_mm) <= self.threshold_ok) &
            (curvature > self.threshold_crack)
        )
        labels[crack_mask] = 'crack'
        return labels

    # ── 전체 실행
    def run(self, pts_raw, z_margin_m=0.05, angle_threshold=35.0):
        self.n_total = len(pts_raw)

        # 1. 이상치 제거
        pts = self.remove_outliers(pts_raw)

        # 2. Z값 분포로 바닥 레이어 탐지
        pts_floor_z, floor_z, z_mask = self.detect_floor_layer(pts, z_margin_m)
        pts_non_floor_z = pts[~z_mask]          # Z 기준 제거점 (벽체·천장)

        # 3. 법선벡터로 벽체 최종 제거
        pts_floor, normal_mask = self.filter_by_normal(pts_floor_z, angle_threshold)
        pts_non_floor_n = pts_floor_z[~normal_mask]  # 법선 기준 추가 제거점

        # 벽체 점군 통합 저장 (히트맵 흰색 표시용)
        wall_parts = [p for p in [pts_non_floor_z, pts_non_floor_n] if len(p) > 0]
        self.pts_wall = np.vstack(wall_parts) if wall_parts else np.empty((0, 3))

        self.n_wall_removed = self.n_total - len(pts_floor)

        if len(pts_floor) < 10:
            raise ValueError(
                '바닥 점군이 너무 적습니다.\n'
                'Z 여유값을 높이거나 데이터를 확인해주세요.'
            )

        # 4~7. 평활도 분석
        coeffs    = self.fit_plane(pts_floor)
        dev_mm    = self.calc_deviation(pts_floor, coeffs)
        curvature = self.calc_curvature(pts_floor)
        labels    = self.classify(dev_mm, curvature)

        self.plane_params = coeffs
        self.results = pd.DataFrame({
            'X(m)':     pts_floor[:, 0],
            'Y(m)':     pts_floor[:, 1],
            'Z(m)':     pts_floor[:, 2],
            '편차(mm)': np.round(dev_mm, 3),
            '곡률':     np.round(curvature, 5),
            '판정':     labels
        })
        return self.results

    def summary(self):
        if self.results is None:
            return {}
        r = self.results
        n = len(r)
        return {
            '총 입력점':      self.n_total,
            '벽체·제거점':    self.n_wall_removed,
            '바닥 분석점':    n,
            '정상 (A)':       int((r['판정'] == 'ok').sum()),
            '크랙 추정 (B)':  int((r['판정'] == 'crack').sum()),
            '돌출 하자 (C)':  int((r['판정'] == 'convex').sum()),
            '최대 편차(mm)':  float(r['편차(mm)'].abs().max()),
            '평균 편차(mm)':  float(r['편차(mm)'].abs().mean()),
        }


# ─────────────────────────────────────────────
#  샘플 데이터 (바닥 + 벽체 포함)
# ─────────────────────────────────────────────
def generate_sample_data(n=500, seed=42):
    rng = np.random.default_rng(seed)

    # 바닥 점군 (Z ≈ 1.000m)
    x = rng.uniform(0, 10, n)
    y = rng.uniform(0, 10, n)
    z = 1.000 + 0.0002 * x - 0.0001 * y + rng.normal(0, 0.001, n)
    crack = (x > 4.5) & (x < 5.0) & (y > 3) & (y < 7)
    z[crack] -= rng.uniform(0.003, 0.008, crack.sum())
    bump = (x > 7) & (x < 8.5) & (y > 7) & (y < 8.5)
    z[bump] += 0.006
    floor_pts = np.column_stack([x, y, z])

    # 벽체 점군 (Z: 1.0~3.5m — 높이 방향으로 분포)
    nw = n // 4
    wx = np.concatenate([np.zeros(nw), np.full(nw, 10.0)])
    wy = np.concatenate([rng.uniform(0, 10, nw), rng.uniform(0, 10, nw)])
    wz = np.concatenate([rng.uniform(1.0, 3.5, nw), rng.uniform(1.0, 3.5, nw)])
    wall_pts = np.column_stack([wx, wy, wz])

    return np.vstack([floor_pts, wall_pts])


# ─────────────────────────────────────────────
#  분석 스레드
# ─────────────────────────────────────────────
class AnalysisThread(QThread):
    finished = pyqtSignal(object)
    error    = pyqtSignal(str)

    def __init__(self, pts, analyzer, z_margin, angle_threshold):
        super().__init__()
        self.pts             = pts
        self.analyzer        = analyzer
        self.z_margin        = z_margin
        self.angle_threshold = angle_threshold

    def run(self):
        try:
            results = self.analyzer.run(
                self.pts,
                z_margin_m=self.z_margin,
                angle_threshold=self.angle_threshold
            )
            self.finished.emit(results)
        except Exception as e:
            self.error.emit(str(e))


# ─────────────────────────────────────────────
#  히트맵 캔버스
# ─────────────────────────────────────────────
class HeatmapCanvas(FigureCanvas):
    def __init__(self):
        self.fig = Figure(figsize=(6, 5), facecolor='#1e1e2e')
        super().__init__(self.fig)
        self.fig.subplots_adjust(left=0.1, right=0.95, top=0.92, bottom=0.1)

    def draw_heatmap(self, df, wall_pts=None):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        ax.set_facecolor('#2a2a3e')

        # 벽체 점군 흰색으로 먼저 그리기 (바닥 점 아래 레이어)
        patches = []
        if wall_pts is not None and len(wall_pts) > 0:
            ax.scatter(wall_pts[:, 0] * 1000, wall_pts[:, 1] * 1000,
                       c='#ffffff', s=20, alpha=0.35, edgecolors='none',
                       zorder=1)
            patches.append(mpatches.Patch(color='#ffffff', label='벽체·비바닥'))

        # 바닥 점군 (하자 등급별 색상)
        color_map = {'ok': COLOR_OK, 'crack': COLOR_CRACK, 'convex': COLOR_CONVEX}
        colors = df['판정'].map(color_map)
        ax.scatter(df['X(m)'] * 1000, df['Y(m)'] * 1000,
                   c=colors, s=60, alpha=0.85, edgecolors='none', zorder=2)

        patches += [
            mpatches.Patch(color=COLOR_OK,     label='정상 (A)'),
            mpatches.Patch(color=COLOR_CRACK,  label='크랙 추정 (B)'),
            mpatches.Patch(color=COLOR_CONVEX, label='돌출 하자 (C)'),
        ]
        ax.legend(handles=patches, loc='upper right',
                  facecolor='#2a2a3e', edgecolor='#444466',
                  labelcolor='#e0e0f0', fontsize=9)
        ax.set_title('바닥 평활도 하자 분포 히트맵',
                     color='#e0e0f0', fontsize=12, pad=10)
        ax.set_xlabel('X (mm)', color='#aaaacc', fontsize=9)
        ax.set_ylabel('Y (mm)', color='#aaaacc', fontsize=9)
        ax.tick_params(colors='#aaaacc', labelsize=8)
        for sp in ax.spines.values():
            sp.set_edgecolor('#444466')
        self.draw()

    def draw_3d(self, df, wall_pts=None):
        self.fig.clear()
        ax = self.fig.add_subplot(111, projection='3d')
        ax.set_facecolor('#2a2a3e')
        self.fig.patch.set_facecolor('#1e1e2e')

        # 벽체 흰색
        if wall_pts is not None and len(wall_pts) > 0:
            ax.scatter(wall_pts[:, 0] * 1000, wall_pts[:, 1] * 1000,
                       wall_pts[:, 2] * 1000,
                       c='#ffffff', s=5, alpha=0.2, edgecolors='none', label='벽체·비바닥')

        # 바닥 점군
        color_map = {'ok': COLOR_OK, 'crack': COLOR_CRACK, 'convex': COLOR_CONVEX}
        colors = df['판정'].map(color_map).tolist()
        ax.scatter(df['X(m)'] * 1000, df['Y(m)'] * 1000, df['Z(m)'] * 1000,
                   c=colors, s=15, alpha=0.8, edgecolors='none')

        # 범례
        from matplotlib.lines import Line2D
        legend_elements = [
            Line2D([0],[0], marker='o', color='w', markerfacecolor=COLOR_OK,     markersize=8, label='정상 (A)'),
            Line2D([0],[0], marker='o', color='w', markerfacecolor=COLOR_CRACK,  markersize=8, label='크랙 추정 (B)'),
            Line2D([0],[0], marker='o', color='w', markerfacecolor=COLOR_CONVEX, markersize=8, label='돌출 하자 (C)'),
            Line2D([0],[0], marker='o', color='w', markerfacecolor='#ffffff',    markersize=8, label='벽체·비바닥'),
        ]
        ax.legend(handles=legend_elements, loc='upper right',
                  facecolor='#2a2a3e', edgecolor='#444466',
                  labelcolor='#e0e0f0', fontsize=8)

        ax.set_title('3D 점군 시각화', color='#e0e0f0', fontsize=12, pad=10)
        ax.set_xlabel('X (mm)', color='#aaaacc', fontsize=8, labelpad=6)
        ax.set_ylabel('Y (mm)', color='#aaaacc', fontsize=8, labelpad=6)
        ax.set_zlabel('Z (mm)', color='#aaaacc', fontsize=8, labelpad=6)
        ax.tick_params(colors='#aaaacc', labelsize=7)
        ax.xaxis.pane.fill = False
        ax.yaxis.pane.fill = False
        ax.zaxis.pane.fill = False
        ax.xaxis.pane.set_edgecolor('#444466')
        ax.yaxis.pane.set_edgecolor('#444466')
        ax.zaxis.pane.set_edgecolor('#444466')
        ax.grid(True, color='#333355', linewidth=0.5)
        self.draw()

    def draw_deviation_hist(self, df):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        ax.set_facecolor('#2a2a3e')
        vals = df['편차(mm)']
        ax.axvspan(-THRESHOLD_OK, THRESHOLD_OK, alpha=0.15,
                   color=COLOR_OK, label='정상 범위 (±3mm)')
        ax.hist(vals, bins=30, color='#7ec8e3', edgecolor='none', alpha=0.8)
        ax.axvline(0,              color='#aaaacc', linewidth=0.8, linestyle='--')
        ax.axvline( THRESHOLD_OK,  color=COLOR_CONVEX, linewidth=1.2, linestyle='--')
        ax.axvline(-THRESHOLD_OK,  color=COLOR_CRACK,  linewidth=1.2, linestyle='--')
        ax.set_title('편차값 분포 히스토그램',
                     color='#e0e0f0', fontsize=12, pad=10)
        ax.set_xlabel('편차 (mm)', color='#aaaacc', fontsize=9)
        ax.set_ylabel('빈도',      color='#aaaacc', fontsize=9)
        ax.tick_params(colors='#aaaacc', labelsize=8)
        for sp in ax.spines.values():
            sp.set_edgecolor('#444466')
        ax.legend(facecolor='#2a2a3e', edgecolor='#444466',
                  labelcolor='#e0e0f0', fontsize=9)
        self.draw()


# ─────────────────────────────────────────────
#  메인 윈도우
# ─────────────────────────────────────────────
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.analyzer = FloorAnalyzer()
        self.pts_raw  = None
        self.results  = None
        self._init_ui()

    def _init_ui(self):
        self.setWindowTitle('센서 기반 바닥 평활도 측정 알고리즘  |  KCS 41 46 01')
        self.setMinimumSize(1200, 780)
        self._apply_dark_theme()
        self.status = QStatusBar()
        self.setStatusBar(self.status)
        self.status.showMessage('데이터를 불러오거나 샘플 데이터를 사용하세요.')

        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QHBoxLayout(central)
        main_layout.setContentsMargins(10, 10, 10, 10)
        main_layout.setSpacing(10)

        splitter = QSplitter(Qt.Horizontal)
        splitter.addWidget(self._build_left_panel())
        splitter.addWidget(self._build_right_panel())
        splitter.setSizes([340, 860])
        main_layout.addWidget(splitter)

    def _build_left_panel(self):
        w = QWidget()
        w.setMaximumWidth(360)
        lay = QVBoxLayout(w)
        lay.setSpacing(12)

        # ── 데이터 입력
        grp_data = QGroupBox('📂  데이터 입력')
        grp_data.setStyleSheet(self._grp_style())
        dl = QVBoxLayout(grp_data)
        self.btn_load = QPushButton('CSV 파일 불러오기')
        self.btn_load.clicked.connect(self.load_csv)
        self.btn_load.setStyleSheet(self._btn_style('#3a7bd5'))
        self.btn_sample = QPushButton('샘플 데이터 사용 (바닥+벽체 포함)')
        self.btn_sample.clicked.connect(self.load_sample)
        self.btn_sample.setStyleSheet(self._btn_style('#555577'))
        self.lbl_file = QLabel('파일 미선택')
        self.lbl_file.setStyleSheet('color:#aaaacc; font-size:11px;')
        self.lbl_file.setWordWrap(True)
        fmt = QLabel('※ CSV 열 형식: X(m), Y(m), Z(m)  헤더 포함, 단위 미터(m)')
        fmt.setStyleSheet('color:#7777aa; font-size:10px;')
        fmt.setWordWrap(True)
        dl.addWidget(self.btn_load)
        dl.addWidget(self.btn_sample)
        dl.addWidget(self.lbl_file)
        dl.addWidget(fmt)

        # ── 판정 기준 설정
        grp_cfg = QGroupBox('⚙️  판정 기준 설정')
        grp_cfg.setStyleSheet(self._grp_style())
        fl = QFormLayout(grp_cfg)
        fl.setSpacing(8)
        self.spin_ok = QDoubleSpinBox()
        self.spin_ok.setRange(0.5, 10.0)
        self.spin_ok.setValue(THRESHOLD_OK)
        self.spin_ok.setSuffix(' mm')
        self.spin_ok.setStyleSheet(self._spin_style())
        self.spin_crack = QDoubleSpinBox()
        self.spin_crack.setRange(0.001, 0.5)
        self.spin_crack.setValue(THRESHOLD_CRACK)
        self.spin_crack.setDecimals(3)
        self.spin_crack.setSingleStep(0.005)
        self.spin_crack.setStyleSheet(self._spin_style())
        fl.addRow('평탄도 허용 편차:', self.spin_ok)
        fl.addRow('곡률 임계값 (크랙):', self.spin_crack)
        note = QLabel('KCS 41 46 01 기준: 3m 직선자 ±3mm')
        note.setStyleSheet('color:#7777aa; font-size:10px;')
        fl.addRow(note)

        # ── 바닥 분리 설정
        grp_floor = QGroupBox('🏗  바닥·벽체 자동 분리')
        grp_floor.setStyleSheet(self._grp_style())
        ffl = QFormLayout(grp_floor)
        ffl.setSpacing(8)

        self.spin_zmargin = QDoubleSpinBox()
        self.spin_zmargin.setRange(0.01, 0.5)
        self.spin_zmargin.setValue(0.05)
        self.spin_zmargin.setSuffix(' m')
        self.spin_zmargin.setDecimals(2)
        self.spin_zmargin.setSingleStep(0.01)
        self.spin_zmargin.setStyleSheet(self._spin_style())

        self.spin_angle = QDoubleSpinBox()
        self.spin_angle.setRange(5.0, 60.0)
        self.spin_angle.setValue(35.0)
        self.spin_angle.setSuffix(' °')
        self.spin_angle.setStyleSheet(self._spin_style())

        floor_note = QLabel(
            '① Z값 분포 분석으로 바닥 높이 자동 탐지\n'
            '② 법선벡터로 벽체·천장 최종 제거\n'
            '→ 모든 데이터에 자동 적용 (BLK360 포함)'
        )
        floor_note.setStyleSheet('color:#7777aa; font-size:10px;')
        floor_note.setWordWrap(True)

        ffl.addRow('Z 여유값 (바닥 두께):', self.spin_zmargin)
        ffl.addRow('법선 각도 임계값:', self.spin_angle)
        ffl.addRow(floor_note)

        # ── 분석 실행
        self.btn_run = QPushButton('▶  분석 실행')
        self.btn_run.clicked.connect(self.run_analysis)
        self.btn_run.setEnabled(False)
        self.btn_run.setStyleSheet(self._btn_style('#27ae60'))
        self.btn_run.setMinimumHeight(40)

        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setVisible(False)
        self.progress.setStyleSheet(
            'QProgressBar{background:#2a2a3e;border:none;border-radius:4px;height:6px;}'
            'QProgressBar::chunk{background:#27ae60;border-radius:4px;}'
        )

        # ── 결과 요약
        grp_sum = QGroupBox('📊  분석 결과 요약')
        grp_sum.setStyleSheet(self._grp_style())
        sl = QVBoxLayout(grp_sum)
        self.summary_text = QTextEdit()
        self.summary_text.setReadOnly(True)
        self.summary_text.setMaximumHeight(200)
        self.summary_text.setStyleSheet(
            'QTextEdit{background:#1a1a2e;color:#e0e0f0;'
            'border:0.5px solid #444466;border-radius:6px;font-size:12px;padding:8px;}'
        )
        self.summary_text.setPlainText('분석 전')
        sl.addWidget(self.summary_text)

        # ── 저장
        self.btn_save = QPushButton('💾  결과 CSV 저장')
        self.btn_save.clicked.connect(self.save_results)
        self.btn_save.setEnabled(False)
        self.btn_save.setStyleSheet(self._btn_style('#8e44ad'))

        lay.addWidget(grp_data)
        lay.addWidget(grp_cfg)
        lay.addWidget(grp_floor)
        lay.addWidget(self.btn_run)
        lay.addWidget(self.progress)
        lay.addWidget(grp_sum)
        lay.addWidget(self.btn_save)
        lay.addStretch()
        return w

    def _build_right_panel(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setSpacing(8)
        self.tabs = QTabWidget()
        self.tabs.setStyleSheet(
            'QTabWidget::pane{background:#1e1e2e;border:0.5px solid #444466;border-radius:8px;}'
            'QTabBar::tab{background:#2a2a3e;color:#aaaacc;padding:8px 20px;border-radius:4px;margin-right:4px;}'
            'QTabBar::tab:selected{background:#3a3a5e;color:#e0e0f0;}'
        )
        self.heatmap   = HeatmapCanvas()
        self.histogram = HeatmapCanvas()
        self.canvas_3d = HeatmapCanvas()
        self.table = QTableWidget()
        self.table.setStyleSheet(
            'QTableWidget{background:#1a1a2e;color:#e0e0f0;gridline-color:#333355;'
            'border:none;font-size:12px;}'
            'QTableWidget::item:selected{background:#3a3a5e;}'
            'QHeaderView::section{background:#2a2a3e;color:#aaaacc;border:none;padding:6px;}'
        )
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.tabs.addTab(self.heatmap,   '🗺  히트맵')
        self.tabs.addTab(self.canvas_3d, '🧊  3D 뷰')
        self.tabs.addTab(self.histogram, '📈  편차 분포')
        self.tabs.addTab(self.table,     '📋  데이터 테이블')
        lay.addWidget(self.tabs)
        return w

    # ── 이벤트
    def load_csv(self):
        path, _ = QFileDialog.getOpenFileName(
            self, 'CSV 파일 선택', '', 'CSV Files (*.csv);;All Files (*)')
        if not path:
            return
        try:
            df = pd.read_csv(path, header=0)
            if df.shape[1] < 3:
                raise ValueError('열이 3개 미만입니다.')
            self.pts_raw = df.iloc[:, :3].values.astype(float)
            self.lbl_file.setText(f'✅ {path.split("/")[-1]}  ({len(self.pts_raw)}점)')
            self.btn_run.setEnabled(True)
            self.status.showMessage(f'{len(self.pts_raw)}개 점 로드 완료.')
        except Exception as e:
            QMessageBox.critical(self, '오류', f'파일 읽기 실패:\n{e}')

    def load_sample(self):
        self.pts_raw = generate_sample_data(n=500)
        total = len(self.pts_raw)
        self.lbl_file.setText(f'✅ 샘플 데이터 ({total}점, 바닥+벽체 포함)')
        self.btn_run.setEnabled(True)
        self.status.showMessage(f'샘플 데이터 로드 완료 ({total}점). 분석을 실행하세요.')

    def run_analysis(self):
        if self.pts_raw is None:
            return
        self.analyzer.threshold_ok     = self.spin_ok.value()
        self.analyzer.threshold_crack  = self.spin_crack.value()
        self.analyzer.threshold_convex = self.spin_ok.value()
        self.btn_run.setEnabled(False)
        self.progress.setVisible(True)
        self.status.showMessage('바닥 자동 분리 및 분석 중...')
        self.thread = AnalysisThread(
            self.pts_raw, self.analyzer,
            z_margin=self.spin_zmargin.value(),
            angle_threshold=self.spin_angle.value()
        )
        self.thread.finished.connect(self.on_analysis_done)
        self.thread.error.connect(self.on_analysis_error)
        self.thread.start()

    def on_analysis_done(self, results):
        self.results = results
        self.progress.setVisible(False)
        self.btn_run.setEnabled(True)
        self.btn_save.setEnabled(True)
        self.heatmap.draw_heatmap(results, wall_pts=self.analyzer.pts_wall)
        self.canvas_3d.draw_3d(results, wall_pts=self.analyzer.pts_wall)
        self.histogram.draw_deviation_hist(results)
        self._fill_table(results)
        s = self.analyzer.summary()
        txt = (
            f"총 입력점:      {s['총 입력점']}개\n"
            f"벽체·제거점:    {s['벽체·제거점']}개  "
            f"({s['벽체·제거점'] / s['총 입력점'] * 100:.1f}%)\n"
            f"바닥 분석점:    {s['바닥 분석점']}개\n"
            f"────────────────\n"
            f"정상  (A):      {s['정상 (A)']}개  "
            f"({s['정상 (A)'] / s['바닥 분석점'] * 100:.1f}%)\n"
            f"크랙 추정 (B):  {s['크랙 추정 (B)']}개  "
            f"({s['크랙 추정 (B)'] / s['바닥 분석점'] * 100:.1f}%)\n"
            f"돌출 하자 (C):  {s['돌출 하자 (C)']}개  "
            f"({s['돌출 하자 (C)'] / s['바닥 분석점'] * 100:.1f}%)\n"
            f"────────────────\n"
            f"최대 편차:      {s['최대 편차(mm)']:.2f} mm\n"
            f"평균 편차:      {s['평균 편차(mm)']:.2f} mm\n"
            f"적용 기준:      KCS 41 46 01 (±{self.analyzer.threshold_ok}mm)"
        )
        self.summary_text.setPlainText(txt)
        self.status.showMessage(
            f'✅ 분석 완료  |  바닥 {s["바닥 분석점"]}점 분석  |  '
            f'벽체 {s["벽체·제거점"]}점 자동 제거'
        )

    def on_analysis_error(self, msg):
        self.progress.setVisible(False)
        self.btn_run.setEnabled(True)
        QMessageBox.critical(self, '분석 오류', msg)
        self.status.showMessage('분석 오류 발생')

    def _fill_table(self, df):
        self.table.clear()
        cols = list(df.columns)
        self.table.setColumnCount(len(cols))
        self.table.setRowCount(len(df))
        self.table.setHorizontalHeaderLabels(cols)
        label_color = {'ok': COLOR_OK, 'crack': COLOR_CRACK, 'convex': COLOR_CONVEX}
        label_text  = {'ok': '정상 (A)', 'crack': '크랙 추정 (B)', 'convex': '돌출 하자 (C)'}
        for i, row in df.iterrows():
            for j, col in enumerate(cols):
                val = row[col]
                if col == '판정':
                    item = QTableWidgetItem(label_text.get(val, val))
                    item.setForeground(QColor(label_color.get(val, '#ffffff')))
                else:
                    item = QTableWidgetItem(str(val))
                item.setTextAlignment(Qt.AlignCenter)
                item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                self.table.setItem(i, j, item)

    def save_results(self):
        if self.results is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, '결과 저장', 'flatness_result.csv', 'CSV Files (*.csv)')
        if path:
            label_text = {'ok': '정상(A)', 'crack': '크랙추정(B)', 'convex': '돌출하자(C)'}
            out = self.results.copy()
            out['판정'] = out['판정'].map(label_text)
            out.to_csv(path, index=False, encoding='utf-8-sig')
            self.status.showMessage(f'저장 완료: {path}')

    def _apply_dark_theme(self):
        self.setStyleSheet(f'''
            QMainWindow, QWidget {{ background:{COLOR_BG}; color:{COLOR_TEXT}; }}
            QSplitter::handle {{ background:#333355; }}
            QLabel {{ color:{COLOR_TEXT}; }}
            QGroupBox {{ color:#ccccee; font-weight:500; border:0.5px solid #444466;
                         border-radius:8px; margin-top:12px; padding-top:8px; }}
            QGroupBox::title {{ subcontrol-origin:margin; left:10px; padding:0 4px; color:#aaaadd; }}
            QStatusBar {{ background:#1a1a2e; color:#7777aa; font-size:11px; }}
        ''')

    def _btn_style(self, color):
        return (f'QPushButton{{background:{color};color:#fff;border:none;border-radius:6px;'
                f'padding:8px 12px;font-size:12px;font-weight:500;}}'
                f'QPushButton:hover{{background:{color}cc;}}'
                f'QPushButton:disabled{{background:#333355;color:#666688;}}')

    def _grp_style(self):
        return ('QGroupBox{color:#ccccee;font-weight:500;border:0.5px solid #444466;'
                'border-radius:8px;margin-top:12px;padding-top:8px;}'
                'QGroupBox::title{subcontrol-origin:margin;left:10px;padding:0 4px;}')

    def _spin_style(self):
        return ('QDoubleSpinBox{background:#2a2a3e;color:#e0e0f0;border:0.5px solid #444466;'
                'border-radius:4px;padding:4px 8px;}'
                'QDoubleSpinBox::up-button,QDoubleSpinBox::down-button{width:16px;background:#3a3a5e;}')


# ─────────────────────────────────────────────
#  진입점
# ─────────────────────────────────────────────
if __name__ == '__main__':
    app = QApplication(sys.argv)
    if platform.system() == 'Windows':
        app.setFont(QFont('Malgun Gothic', 10))
    else:
        app.setFont(QFont('AppleGothic', 10))
    win = MainWindow()
    win.show()
    sys.exit(app.exec_())
