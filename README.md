# IPG Utilization-Pattern Study

DBS용 비충전식 IPG를 분석하는 OMOP CDM v5.4 기반 다기관 연구 패키지입니다.


## 대상 기기

| 모델 | 제조사 | 채널 | concept_id | 공시 수명(개월) |
|---|---|---|---|---|
| Activa PC | Medtronic | dual | 42087050 | 48 |
| Activa SC | Medtronic | single | 42087056 | 60 |
| Vercise PC | Boston Scientific | dual | 42102989 | 60 |
| Infinity | Abbott | dual | 42094394 | 60 |
| Soletra | Medtronic | single | 42100618 | 48 |



| 항목 | 규칙 | 설정 |
|---|---|---|
| 30일 이내 연속 이식 | 하나의 이식 사건으로 병합 (양측 단계적 이식, 같은 시술의 중복 기록) | `MERGE_WINDOW_DAYS` |
| 365일 미만 재이식 | 조기 재시술로 보고 해당 기기를 **중도절단**, 새 기기는 별도 에피소드 | `MIN_INTERVAL_DAYS` |
| 공시 수명 2배 초과 간격 | **제외하지 않음** (민감도 분석에서만 제외) | `APPLY_UPPER_BOUND` |
| 교체 순서 | 병합 후 이식 사건 번호 | |
| 교체 순서 Cox 분석 | 주분석은 이중채널 기기(Activa PC, Vercise PC, Infinity) | |


## 필요 패키지

- DB 연결: DatabaseConnector, SqlRender
- 생존분석: survival, survminer
- 데이터 처리: dplyr, tidyr, readr, purrr, tibble, stringr, forcats
- 시각화: ggplot2, scales, patchwork, ggalluvial

## 실행 방법

1. `CodeToRun.R`의 1번 섹션(DB 접속 정보)을 기관 환경에 맞게 수정합니다. 2번 섹션은 모든 기관에서 동일해야 하므로 수정하지 않습니다.
2. R에서 다음을 실행합니다.

   ```r
   source("CodeToRun.R")
   ```

3. `run_status.csv`에서 실패한 단계가 없는지 확인합니다.

## 결과 확인 및 회신

결과는 `result/<databaseId>/`에 저장됩니다.

```
result/<databaseId>/
├── *.csv             집계 결과
├── run_status.csv    단계별 성공/실패 기록
├── pdf/, png/        그림
└── local_only/       환자수준 파일 (회신 금지)
```

**`local_only/`를 제외한 나머지를 회신해 주세요.** 환자수준 파일은 기관 밖으로 나가지 않으며, 중앙 분석은 집계 결과만 사용합니다.

CSV의 시간 단위는 모두 일(day)입니다.