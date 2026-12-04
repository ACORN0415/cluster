# cluster

[English](README.md)

## 실루엣 실험 · 1차 최적화

- 삼각 거리 배열을 순회하며 양쪽 관측치에 누적하던 계산을, 스레드가 각 관측치의 출력 행을 독점하는 방식으로 바꿨습니다. 관측치별 거리의 더하기 순서는 유지했습니다.
- 4,200행에서 원본 121.4ms, 수정본 8스레드 148.0ms였습니다. 거리 행렬을 이미 계산한 상태에서 측정했으며 이 구현은 실험용입니다.

## 설치 및 실행

```sh
git clone --branch silhouette-openmp-experiment https://github.com/ACORN0415/cluster.git
cd cluster
R CMD INSTALL .
```

OpenMP 빌드에서 R을 시작하기 전에 `OMP_NUM_THREADS=8`을 설정하면 8스레드 경로를 시험할 수 있습니다.

## 원본과 수정본 비교

Ryzen 5 5600과 R 4.1.2에서 동일한 입력을 별도의 R 프로세스로 실행했습니다. 합성 데이터 시드는 `20261203`이며, 워밍업 1회 후 3회 실행 시간의 중앙값을 밀리초 단위로 기록했습니다. 열 이름의 숫자는 작업자 수입니다. 데이터셋 표기는 영문 문서와 동일합니다.

| 입력 | 원본 1 | 수정본 1 | 수정본 8 | 결과 |
| --- | ---: | ---: | ---: | --- |
| iris, 150 rows with observed species groups | 0.145 | 0.142 | 0.159 | 일치 |
| 1200 rows x 8, four groups, packed dist | 4.042 | 3.887 | 3.878 | 일치 |
| 4200 rows x 8, four groups, packed dist | 121.38 | 115.87 | 147.98 | 일치 |

반환값, 속성, 경고를 비교했습니다. 수치가 정확히 일치하지 않는 경우에는 상대 허용 오차 `1e-12` 이내인지 확인했습니다.

## 확장 최적화

packed 거리와 행렬 거리를 직접 읽고 작업자별 작업 공간을 행 타일 단위로 제한합니다. 거리를 미리 계산한 4,200행에서 1차 수정본 125.6ms가 확장 경로 12.3ms로 줄었습니다.

[전체 프로젝트의 확장 벤치마크](https://github.com/ACORN0415/r-package-performance/blob/main/README.ko.md#확장-검증)
