# omnimeta

Jin Hyun Nam (Bio-Health Big Data Lab) · [English](https://elflini.github.io/omnimeta/)

메타분석(MA)과 네트워크메타분석(NMA)을 빈도주의·베이지안 방식으로 모두 다루는 R 패키지입니다. 같은 데이터 객체를 두 방식에 그대로 넣고, 같은 함수로 표와 그림을 얻습니다.

![forest plot](man/figures/README-forest.png)

## 설치

컴파일이 필요 없는 순수 R 패키지입니다. Rtools, JAGS, Stan이 없어도 됩니다. R 4.1 이상이 필요합니다.

### Windows

R 4.4 이상에서 아래 두 줄을 실행합니다.

```r
install.packages("ggplot2")
install.packages("https://elflini.github.io/omnimeta/downloads/omnimeta_0.1.3.zip",
                 repos = NULL, type = "win.binary")
```

zip을 직접 내려받았다면 **압축을 풀지 말고** `install.packages(file.choose(), repos = NULL, type = "win.binary")`로 파일을 고릅니다.

### macOS, Linux, R 4.1~4.3

```r
install.packages("ggplot2")
install.packages("https://elflini.github.io/omnimeta/downloads/omnimeta_0.1.3.tar.gz",
                 repos = NULL, type = "source")
```

### GitHub에서 바로 설치

```r
install.packages("remotes")
remotes::install_github("elflini/omnimeta")
```

### 선택 패키지

Word/Excel 내보내기, GLMM, Cox 모형, JAGS 엔진을 쓸 때만 필요합니다.

```r
install.packages(c("flextable", "officer", "openxlsx", "lme4", "survival", "rjags"))
```

## 5분 사용법

```r
library(omnimeta)

# 1. 메타분석
es  <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
fit <- ma(es)                      # 빈도주의 (REML + Hartung-Knapp)
bay <- ma_bayes(es)                # 베이지안
plot_forest(fit)

# 2. 네트워크메타분석
nd  <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
net <- nma(nd)
bnt <- nma_bayes(nd)
tab_league(net, bnt)               # 아래 삼각: 빈도주의, 위 삼각: 베이지안
plot_network(nd)

# 3. 한 번에 모두
om_report(net, "report.html")      # 가능한 모든 표와 그림
save_tables(all_tables(net), "tables.docx")
all_plots(net, folder = "figures", device = "pdf")
```

- [**함수 매뉴얼**](https://elflini.github.io/omnimeta/manual/omnimeta-functions.html): 모든 함수를 한 페이지에서 검색, R에서는 `om_manual()`
- [전통적 메타분석 매뉴얼](https://elflini.github.io/omnimeta/manual/omnimeta-ma.html): `vignette("omnimeta-ma")`
- [네트워크메타분석 매뉴얼](https://elflini.github.io/omnimeta/manual/omnimeta-nma.html): `vignette("omnimeta-nma")`
- [전체 요약](https://elflini.github.io/omnimeta/manual/omnimeta.html): `vignette("omnimeta")`

## 지원 outcome

| 유형 | measure | 입력 |
|---|---|---|
| 이분형 | OR, RR, RD, PETO, ASD | 사건 수, 표본 수 |
| 연속형 | MD, SMD, SMDD, SMDG, ROM, VR, CVR | 평균, 표준편차, 표본 수 |
| 생존 | HR | HR과 신뢰구간, logHR과 SE, O-E와 V, p값과 사건 수, 환자 단위 자료 |
| 발생률 | IRR, IRD | 사건 수, 인년 |
| 단일군 비율 | PLO, PLN, PRAW, PAS, PFT | 사건 수, 표본 수 |
| 단일군 평균·발생률 | MEAN, MLN, RATE, RATER | |
| 상관 | ZCOR, COR | r, 표본 수 |
| 일반형 | GEN, GENR, RMSTD | 효과와 SE 또는 신뢰구간 |
| 진단정확도 | `ma_dta()` | TP, FP, FN, TN |

NMA의 군별 입력은 OR, RR, RD, ASD, HR, MD, SMD, ROM, IRR, IRD를 받고, 나머지는 비교 단위 효과로 입력합니다.

## 엔진

- **빈도주의 MA**: 역분산, Mantel-Haenszel, Peto, GLMM. tau² 추정 8종, Hartung-Knapp, 예측구간.
- **빈도주의 NMA**: 다군 시험의 공분산을 반영한 일반화최소제곱(netmeta의 그래프이론 방식과 같은 결과), GLMM, 메타회귀, 가법 성분모형.
- **베이지안**: 정규우도는 tau 격자 위의 정확 표본추출(수렴 진단 불필요), 이항·포아송 우도는 내장 해밀토니안 몬테카를로. `engine = "jags"`로 JAGS도 쓸 수 있고, `jags_code()`가 부록용 코드를 만들어 줍니다.

## 검증

계산은 모두 직접 구현했고 metafor, meta, netmeta, gemtc, mada, JAGS와 대조했습니다. 대조 시험은 `tests/testthat`에 있습니다.

## 알아둘 점

- 노드분할은 다군 시험의 불일치를 두 군에 똑같이 나누는 대칭 방식(White 2015)입니다. 기준 치료를 바꿔도 결과가 같습니다. netmeta(역산 방식)나 gemtc와는 다군 시험이 있을 때 값이 조금 다를 수 있습니다.
- GRADE/CINeMA 확실성 등급은 자동으로 판정하지 않습니다. 기여도 행렬 등 판단 재료를 만들고, 등급은 `tab_sof(certainty = )`에 직접 입력합니다.
- 아직 없는 기능: 다변량·다수준 메타분석, 용량반응 메타분석, 기저위험 메타회귀, Copas 선택모형, 비정형 생존 NMA(비례위험 가정 없는 모형).
- `hr_network`와 `rob_example`은 모의 데이터입니다. 나머지 예제 데이터는 metadat 패키지(GPL)에서 가져온 출판 자료입니다.

## 라이선스

GPL (>= 3)
