<p align="center">
  <img src="assets/banner.jpg" alt="BioQ-Tox - 펩타이드, 단백질, 소분자: 공개된 레시피, 공개된 숫자, 밝혀 둔 한계" width="100%">
</p>

<p align="center">
  <a href="README.md"><b>English</b></a> ·
  <a href="https://bioq.bio/toxicity-guide?lang=ko"><b>BioQ에서 바로 써 보기</b></a> ·
  <a href="#세-가지-모델">모델</a> ·
  <a href="#순위가-아니라-측정">순위가 아니라 측정</a> ·
  <a href="benchmarks/README.md">벤치마크 페이지</a> ·
  <a href="DATA_PROVENANCE.md">데이터와 이용 조건</a>
</p>

# BioQ-Tox

**펩타이드, 단백질, 소분자를 위한 오픈 독성 모델. 레시피, 데이터 이용 조건, 한계를 모든 숫자 옆에 함께 적었습니다.**

제품에 넣어 쓸 수 있는 독성 모델은 드뭅니다. 공개된 예측기는 대부분 라이선스가 없거나, 가중치를 주지 않거나, 답이 새어 들어간 데이터로
점수를 낸 것입니다. BioQ-Tox는 AI3 Inc.가 서비스에 쓸 만한 모델을 찾지 못한 곳에서 직접 만든 모델 모음입니다. 모델이 읽는 대상으로 이름을
붙인 한 가족이고, 우리가 만들 수 있는 가장 강한 단순 기준선과 견주어 쟀으며, 이기지 못하는 곳도 함께 공개합니다.
같은 모델이 [BioQ](https://bioq.bio/toxicity-guide?lang=ko)의 독성 판정 뒤에서 돌아갑니다.

## 왜 BioQ-Tox인가

- **직접 돌려 볼 수 있는 레시피.** 이 저장소의 스크립트로 공개 데이터에서 모델을 다시 만들거나, 공개한 가중치를 불러다 쓸 수 있습니다.
  모델 파일은 평범한 `.npz` 배열과 JSON 파일 하나입니다. pickle을 쓰지 않고, 불러올 때 실행되는 코드도 없습니다.
- **할 수 없는 말을 먼저 적은 숫자.** 모든 모델 카드에는 길이, 조성, 상동성, 분류군 기준선이 같은 시험 서열·화합물이 얼마나 새로운지에 따라 나뉘어
  함께 실려 있습니다. BioQ-Toxin은 생물의 분류군만 아는 모델이 AUROC 0.946인데 모델은 0.961입니다. 카드 첫 장에 그렇게 적었습니다.
- **순위 주장은 하지 않습니다.** 세 모델 모두 다른 공개 모델을 이긴다고 확인된 적이 없습니다. 공정하게 할 수 있는 비교는 해서
  [공개했고](#순위가-아니라-측정), 정보가 새어 들어가 우리에게 불리하거나 유리해진 비교도 그대로 적었습니다.
- **데이터 이용 조건을 문서로.** [DATA_PROVENANCE.md](DATA_PROVENANCE.md)가 모든 출처의 조건을 원문 그대로 인용합니다. 조건이 불분명하면
  이 페이지가 그렇다고 말하고 우리가 어떻게 정했는지 적습니다. BioQ-Hemo 서비스 모델의 가중치는 비공개로 두고, BioQ-Mito 가중치는 출처를 표기하고 서면 확인 없이 공개했습니다. 자세한 내용은 `DATA_PROVENANCE.md`에 있습니다.
- **작고 로컬에서 돕니다.** 서열 모델은 CPU와 고정 버전의 ESM-2 650M 임베딩이면, 분자 모델은 RDKit이면 점수를 냅니다. Apache-2.0입니다.

## 세 가지 모델

| 모델 | 읽는 대상 | 묻는 것 | 코드 | 가중치 | 어디서 쟀나 |
|---|---|---|---|---|---|
| **BioQ-Hemo** | 펩타이드, 5~200 잔기 | 사람 적혈구 용혈(실험적 세포독성 헤드 포함) | Apache-2.0, [HEMO.md](HEMO.md) | DBAASP만으로 만든 모델이 여기 있습니다(`models/biotox-dbaasp-v1`). BioQ 서비스 뒤의 더 큰 모델은 학습 풀에 이용 조건이 불분명한 자료가 있어 **공개하지 않았습니다** | [MODEL_CARD.md](MODEL_CARD.md): 시험 군집 408개에서 AUROC 0.79(95% 구간 0.72~0.87), 학습 자료와 다른 펩타이드에서의 성능 |
| **BioQ-Toxin** | 단백질, 36~1000 잔기 | 알려진 천연 독소(UniProt 키워드 KW-0800)와 닮았는가? | Apache-2.0, [TOXIN.md](TOXIN.md) | 공개, `weights/toxin-0.1`(Apache-2.0, UniProt CC BY 4.0) | [MODEL_CARD_TOXIN.md](MODEL_CARD_TOXIN.md): UniProt에 새로 등록된 독소에서 AUROC 0.961, **분류군만 아는 모델은 0.946**, 공개된 설계 단백질 1,000개 채점 |
| **BioQ-Mito** | 소분자(SMILES) | Tox21 HepG2 시험에서 미토콘드리아 막전위를 교란하는가? | Apache-2.0, [mito/](mito/) | 공개, `mito/weights/mito_membrane_potential`(Apache-2.0, Tox21 출처 표기, NCATS의 서면 확인은 받지 않음. [이용 조건](mito/weights/README.md)). 레시피로 공개 PubChem 자료에서 다시 만들 수도 있습니다 | [mito/MODEL_CARD.md](mito/MODEL_CARD.md): AUROC 0.93(0.92~0.94), 12개 물성 모델은 0.86, 가장 가까운 학습 화합물 유사도가 0.4 미만인 곳에서는 0.89 |

모두 선별용 신호입니다. 표시(flag)는 "닮았다"는 뜻이고, 표시가 없다는 것은 안전하다는 진술이 아닙니다. 각 모델이 어느 범위에서 측정됐는지는 카드에
적혀 있습니다.

**어떤 모델을 언제 쓰나.** BioQ-Hemo는 짧은 후보 펩타이드를 용혈 위험 순서로 정렬할 때 씁니다(공개 모델의 학습 펩타이드 길이 중앙값은 18잔기입니다).
BioQ-Toxin은 36잔기 이상 단백질에 쓰며, ToxinPred 3.0보다 분명히 나은 구간은 51잔기부터입니다. 35잔기 이하 펩타이드는 ToxinPred 3.0을 쓰세요(아래에서 비교했습니다).
BioQ-Mito는 BioQ에 함께 올라온 공개 모델들을 대신하는 것이 아니라, 소분자에 대한 신호 하나로 곁들여 보세요.

## 순위가 아니라 측정

2026-12-02에 한 비교입니다. 점수를 보기 전에 시험 설계를 먼저 적었고, 정보 유출을 통제했으며, 짝지은 95% 구간을 냈습니다.
집계 숫자만 싣고, 시험 설계와 한계는 [`benchmarks/`](benchmarks/README.md)에 있습니다.

| 비교 | 결과 | 해석 |
|---|---|---|
| **BioQ-Toxin 대 ToxinPred 3.0**, 같은 서열 ([카드](MODEL_CARD_TOXIN.md)) | 51~100 잔기에서 AUROC 0.937 대 0.758, 101~200 잔기에서 0.939 대 0.800(차이 +0.18, +0.14, 구간이 0을 제외). 35잔기 이하에서는 ToxinPred 3.0이 더 높음: 0.839 대 0.702 | 51잔기부터 시험 결과가 더 좋습니다. 짧은 펩타이드는 ToxinPred 3.0에 맡기세요. 순위 주장은 없습니다. |
| **BioQ-Mito 대 ADMET-AI**, Tox21 SR-MMP ([페이지](benchmarks/mito-vs-admet-ai/README.md)) | 표준 TDC 시험 집합에서 시험 분자를 우리 학습에서 모두 뺀 결과 0.906 대 0.952. ADMET-AI의 학습 스크립트는 시험 분자를 포함한 TDC 전체를 쓰므로 깨끗한 비교가 아닙니다. 같은 유출이 우리 모델에는 0.993을 줍니다. 정보 유출이 없는 작은 집합(280개 분자, 우리가 정한 최소 300개에 못 미쳐 참고용)에서는 0.888 대 0.870, 차이 +0.018(-0.018~+0.059) | 결론이 나지 않았습니다. 더 낫다고 주장하지 않으며, 표준 분할로는 더 못하다고도 말할 수 없습니다. |
| **BioQ-Hemo 대 HemoPI 2.0**, 정제 뒤 남은 펩타이드 ([페이지](benchmarks/hemo-vs-hemopi2/README.md)) | 사전에 정한 깨끗한 시험 집합이 **0개**였습니다. 공개된 용혈 자료는 어느 쪽 학습 자료와든 겹칩니다. 사후에 줄여 만든 두 집합(84개, 82개)에서 서비스 모델 0.741 대 0.636, 공개 DBAASP 전용 모델 0.687 대 0.597이고, 두 경우 모두 구간이 0을 포함합니다 | 뚜렷한 차이가 없습니다. 공개 자료로는 판가름할 수 없고, 새로운 적혈구 측정이 있어야 합니다. |
| **DBAASP 전용 레시피 대 풀링 레시피** ([페이지](benchmarks/hemo-clean-pool/README.md)) | DBAASP 라벨로 군집 단위 교차검증: DBAASP 전용 레시피가 풀링 레시피보다 나쁘지 않음(0.760 대 0.721). 같은 펩타이드를 TIGER 라벨로 채점하면 동률(차이 -0.001) | 이용 조건이 가장 분명한 출처만으로 학습해도 잴 수 있는 손해는 없었습니다. 라벨 출처에 따라 답이 달라지니 둘 다 읽어야 합니다. |

## 빠른 시작

```bash
git clone https://github.com/ai3inc/bioq-tox && cd bioq-tox
pip install -e ".[esm,test]"
```

```bash
# BioQ-Hemo: 공개 가중치로 펩타이드 점수 내기(처음에는 고정 버전 ESM-2 650M, 약 2.6 GB를 내려받습니다)
biotox score --model models/biotox-dbaasp-v1 --seq GIGAVLKVLTTGLPALISWIKRKRQQ

# BioQ-Toxin: 단백질이 알려진 천연 독소와 닮았는가? (PATH에 MMseqs2 필요)
python -m biotox.toxin score --model weights/toxin-0.1 --seq MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV
```

```python
from biotox import BioToxModel
m = BioToxModel.load("models/biotox-dbaasp-v1")        # NumPy 배열만 읽습니다. ESM-2는 처음 점수를 낼 때 불러옵니다
m.score(["GIGAVLKVLTTGLPALISWIKRKRQQ"])                 # 점수, 표시, 가지별 점수, cytotoxicity_score
```

점수는 후보를 줄 세우는 **순위 점수**이지 확률이 아니며, 혼자 넣어도 천 개와 함께 넣어도 같은 값이 나옵니다. 표시는 고정된 기준 집단에서
뚜렷이 위험한 쪽 끝에 붙습니다. 표시가 없다고 안전하다는 뜻은 아닙니다.

**BioQ-Mito 다시 만들기**(공개한 [가중치](mito/weights/README.md)를 불러 써도 됩니다). 라벨은 공개된 PubChem 기탁 하나, Tox21 HepG2 막전위 시험(AID 720637)에서
나옵니다. [`mito/scripts/`](mito/scripts)에 내려받기, 표 만들기, 학습, 평가 단계가 순서대로 있고
[mito/README.md](mito/README.md#rebuild)에 정리돼 있습니다. 실행은 결정적이어서, 전체를 한 번 더 돌려도 시험 숫자가 모두 같게 나왔습니다.

## 제품에서 쓰기

위 세 모델은 펩타이드, 단백질, 항체, 소분자를 한 화면에서 보는 독성 판정의 일부입니다. 나머지 질문(CYP, hERG, 피부, 면역원성 등)은
우리가 검증한 공개 모델이 맡고, 행마다 출처, 라이선스, 근거 등급, 적용 범위가 함께 표시됩니다.

- **[BioQ 독성 판정](https://bioq.bio/toxicity-guide?lang=ko)** - SMILES, 펩타이드나 단백질 서열, 항체의 VH와 VL을 붙여 넣으세요.
  8개 언어로 제공되고, 모든 행에 무엇으로 학습했는지와 어디서부터 믿을 수 없는지가 적혀 있습니다.
- **[BioQ API](https://bioq.bio/docs)** - `POST /api/v1/tox/predict`가 분자, 펩타이드, 단백질, 항체에 대해 같은 행을 JSON으로 돌려줍니다.
  로그인해서 키를 받으세요. 실험실과 기관이 화합물에 대해 실제로 기록한 측정값(ToxCast, Tox21, DILIrank, hERG Central 등)도 예측과
  일부러 분리해서 볼 수 있습니다.
- **[AI3 Discovery](https://ai3discovery.com/research)** - 연구팀의 검토가 연구에서 이름 붙은 화합물과 설계 단백질에 대해 같은 표시를 읽고,
  결과는 사이트에 글로 정리됩니다.
- **AI3 Inc.의 다른 공개 작업** - [pepbench-nc-hemolytic](https://github.com/ai3inc/pepbench-nc-hemolytic)(PepBenchmark 용혈 과제에서 논문 레시피를 재현한 위에 99.26 ROC-AUC를 낸 공개 모델 25개. BioQ가 서비스하는 모델이 아니라 벤치마크용입니다),
  [opentoolsearch](https://github.com/ai3inc/opentoolsearch)(에이전트를 위한 오픈 도구 검색),
  [toxgate-tdc](https://github.com/ai3inc/toxgate-tdc)(TDC 벤치마크에서 돌린 소분자 ADMET 실험, 이기지 못한 부분 포함).

## 이름, 그리고 바꾸지 않은 이름

| 이름 | 이전 이름 | 그대로인 것 |
|---|---|---|
| BioQ-Hemo | BioTox | Python 패키지 `biotox`, 명령 `biotox`, 폴더 `models/biotox-dbaasp-v1` |
| BioQ-Toxin | `ptox-toxin`, BioTox-Toxin | 모듈 `biotox.toxin`, 폴더 `weights/toxin-0.1`, API id `ptox-toxin` |
| BioQ-Mito | `stox-own` | Python 패키지 `stox_own`, API 행 id `mito_membrane_potential_tox21` |

코드와 API 식별자는 이미 만든 것이 깨지지 않도록 이름을 유지했습니다. 0.3.1까지의 릴리스에는 이전 이름이 남아 있고, 옛 주소
`github.com/latemonk/biotox`는 이곳으로 연결됩니다.

## 한계, 한곳에 모아서

- 어떤 모델도 만든 공개 데이터 밖의 독립 실험실 근거는 없습니다. 공개된 용혈 자료는 대부분 한 데이터베이스를 다시 읽은 것이고, 같은 펩타이드에 붙은
  라벨이 두 출처 사이에서 일치하는 비율은 82~89%뿐이어서 어떤 용혈 모델도 그 이상은 보여 줄 수 없습니다.
- 세포 시험에서의 미토콘드리아 막전위 교란은 사람에 대한 해악이 아닙니다. 양성은 흔히 세포독성이나 시험 간섭입니다.
- 설계 단백질은 BioQ-Toxin이 학습한 범위 밖입니다. 공개된 설계 단백질 1,000개에서 0.8%를 표시하고 10.9%는 판단을 보류합니다([카드](MODEL_CARD_TOXIN.md)).
- "표시 없음"(clear) 판정은 어디서도 안전하다는 진술이 아닙니다.

## 시험 실행

```bash
pip install -e ".[test]" && pytest -q          # BioQ-Hemo, BioQ-Toxin: GPU, 내려받기, 데이터 모두 불필요
cd mito && pip install -e ".[test]" && pytest -q   # BioQ-Mito (RDKit 필요, mito/pyproject.toml 참고)
```

## 라이선스와 출처

이 저장소의 코드는 Apache-2.0입니다([LICENSE](LICENSE), [NOTICE](NOTICE)). 데이터 출처와 이용 조건:
[DATA_PROVENANCE.md](DATA_PROVENANCE.md), [DATA_PROVENANCE_TOXIN.md](DATA_PROVENANCE_TOXIN.md), [mito/DATA_PROVENANCE.md](mito/DATA_PROVENANCE.md).
AI3 Inc.가 만들었습니다. [ai3discovery.com](https://ai3discovery.com)
