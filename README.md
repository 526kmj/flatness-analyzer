# 바닥 평활도 분석 시스템 (Floor Flatness Analyzer)

센서 기반 바닥 평활도 측정 및 분석 도구입니다. **KCS 41 46 01 기준**을 적용하여 바닥의 평활도를 자동으로 분석합니다.

## 📋 주요 기능

- **자동 바닥 레이어 탐지**: Z값 분포 기반 바닥 자동 인식
- **벽체 자동 제거**: 법선벡터를 이용한 정확한 벽체 및 천장 필터링
- **평활도 분석**: 최소제곱법으로 가상 평면 생성 및 편차 계산
- **하자 분류**: 정상(A), 크랙 추정(B), 돌출 하자(C) 3단계 분류
- **시각화**: 히트맵, 3D 뷰, 편차 분포 그래프
- **결과 저장**: CSV 형식으로 분석 결과 내보내기

## 🚀 빠른 시작

### 1. 저장소 복제
```bash
git clone https://github.com/yourusername/flatness-analyzer.git
cd flatness-analyzer
```

### 2. 라이브러리 설치
```bash
pip install -r requirements.txt
```

또는 M1/M2 Mac 사용자:
```bash
arch -arm64 python3 -m pip install -r requirements.txt
```

### 3. 프로그램 실행
```bash
python flatness_analyzer.py
```

## 📊 사용 방법

### GUI 화면 안내

1. **데이터 로드**
   - "📂 CSV 파일 로드" 또는 "🎲 샘플 데이터"로 포인트 클라우드 로드

2. **분석 설정**
   - **정상 한계(mm)**: 기본값 3.0 (±3mm)
   - **Z 여유값(m)**: 바닥 레이어 감지 범위, 기본값 0.05
   - **각도 임계값(°)**: 벽체 판별 임계값, 기본값 35°

3. **분석 실행**
   - "🔍 분석 실행" 버튼 클릭

4. **결과 확인**
   - **🗺 히트맵**: 공간상 편차 시각화
   - **🧊 3D 뷰**: 3차원 포인트 클라우드
   - **📈 편차 분포**: 편차값 히스토그램
   - **📋 데이터 테이블**: 각 포인트의 상세 정보

5. **결과 저장**
   - "💾 결과 CSV 저장" 클릭

### CSV 입력 형식

최소 3개의 열 필요:
```
X(m),Y(m),Z(m)
0.0,0.0,1.234
0.1,0.0,1.235
...
```

## 📐 분석 기준 (KCS 41 46 01)

| 판정 | 조건 | 설명 |
|------|------|------|
| 정상 (A) | \|편차\| ≤ 3mm | 평활도 기준 만족 |
| 크랙 추정 (B) | \|편차\| ≤ 3mm AND 곡률 > 0.04 | 미세 균열 의심 |
| 돌출 하자 (C) | 편차 > 3mm | 돌출된 부분 |

## 🛠️ 기술 스택

- **Python 3.7+**
- **PyQt5**: GUI 프레임워크
- **NumPy/SciPy**: 수치 계산 및 기하학 처리
- **Pandas**: 데이터 프레임 관리
- **Matplotlib**: 그래프 시각화

## 📁 프로젝트 구조

```
flatness-analyzer/
├── flatness_analyzer.py    # 메인 프로그램
├── requirements.txt         # 의존성 목록
├── README.md               # 이 파일
├── .gitignore              # Git 무시 파일
└── sample_data/            # (선택) 샘플 데이터
    └── example.csv
```

## 🐛 문제 해결

### PyQt5 설치 오류
```bash
# Ubuntu/Debian
sudo apt-get install python3-pyqt5

# Fedora
sudo dnf install python3-PyQt5

# macOS (Homebrew)
brew install pyqt5
```

### 폰트 문제 (한글 깨짐)
- **Mac**: AppleGothic 자동 적용
- **Windows**: Malgun Gothic 자동 적용
- **Linux**: 필요시 나눔고딕 설치 권장

### M1/M2 Mac에서 의존성 설치 실패
```bash
arch -arm64 python3 -m pip install -r requirements.txt
```

## 📝 라이선스

MIT License - 자유롭게 사용, 수정, 배포 가능

## 👨‍💻 기여 방법

1. Fork 해주세요
2. Feature 브랜치 생성 (`git checkout -b feature/AmazingFeature`)
3. 변경사항 커밋 (`git commit -m 'Add some AmazingFeature'`)
4. 브랜치에 Push (`git push origin feature/AmazingFeature`)
5. Pull Request 생성

## 📞 문의

문제나 제안사항이 있으면 Issues 탭에서 제시해주세요.

---

**Version**: 1.0.0  
**Last Updated**: 2024
