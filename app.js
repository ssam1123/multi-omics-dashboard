/**
 * ==========================================================================
 * 지능형 멀티오믹스 통합 분석 대시보드 - 코어 자바스크립트 엔진
 * ==========================================================================
 * 이 파일은 웹 브라우저 내에서 직접 데이터를 파싱하고, Spearman 및 Pearson
 * 상관계수를 연산하며, Chart.js 시각화를 렌더링하고, PubMed/KEGG 정보를
 * 동적으로 화면에 바인딩하는 모든 비즈니스 로직을 관리합니다.
 */

// 1. 상태 관리용 전역 객체 (Global Application State)
const state = {
  rnaRawData: null,          // 로드된 RNA-seq CSV 날것의 데이터
  proteinRawData: null,      // 로드된 Protein CSV 날것의 데이터
  biologicalPathways: null,  // PubMed & KEGG 요약 정보 (JSON)
  analysisResults: [],       // 상관분석 완료된 유전자별 데이터 목록
  selectedGene: null,        // 현재 사용자가 선택하여 보고 있는 유전자 이름
  
  // Chart.js 인스턴스 보관용 (차트 재생성 시 기존 인스턴스 파괴용)
  charts: {
    dualAxis: null,
    rankBar: null,
    scatter: null   // [추가 기능 ④] 산점도 차트 인스턴스
  }
};

// 2. 수학 및 통계 분석 엔진 (Bioinformatics Calc Library in JS)

/**
 * 주어진 데이터 배열의 순위(Rank) 배열을 계산합니다. (동순위 평균 처리 포함)
 * Spearman 상관계수를 구하기 위해 실수 값을 순위 값으로 변환할 때 쓰입니다.
 * @param {Array<number>} arr - 순위를 매길 숫자 배열
 * @returns {Array<number>} - 계산된 순위 배열
 */
function getRanks(arr) {
  const sorted = arr.map((val, idx) => ({ val, idx })).sort((a, b) => a.val - b.val);
  const ranks = new Array(arr.length);
  
  let i = 0;
  while (i < sorted.length) {
    let j = i;
    // 동순위(값의 크기가 소수점 아래까지 정확히 같은 경우) 범위 찾기
    while (j < sorted.length - 1 && sorted[j + 1].val === sorted[i].val) {
      j++;
    }
    
    // 동순위의 평균 순위 구하기 (1-indexed 순위 적용)
    const rankSum = ((i + 1) + (j + 1)) * (j - i + 1) / 2;
    const averageRank = rankSum / (j - i + 1);
    
    // 평균 순위를 원본 인덱스 위치에 배정
    for (let k = i; k <= j; k++) {
      ranks[sorted[k].idx] = averageRank;
    }
    i = j + 1;
  }
  return ranks;
}

/**
 * 두 배열의 Pearson(피어슨) 선형 상관계수를 계산합니다.
 * @param {Array<number>} x - x축 값 배열 (예: RNA 발현량)
 * @param {Array<number>} y - y축 값 배열 (예: 단백질 발현량)
 * @returns {number} - Pearson 상관계수 r (-1에서 1 사이)
 */
function calculatePearson(x, y) {
  const n = x.length;
  if (n === 0 || n !== y.length) return 0;
  
  const meanX = x.reduce((a, b) => a + b, 0) / n;
  const meanY = y.reduce((a, b) => a + b, 0) / n;
  
  let num = 0;
  let denX = 0;
  let denY = 0;
  
  for (let i = 0; i < n; i++) {
    const diffX = x[i] - meanX;
    const diffY = y[i] - meanY;
    num += diffX * diffY;
    denX += diffX * diffX;
    denY += diffY * diffY;
  }
  
  if (denX === 0 || denY === 0) return 0;
  return num / Math.sqrt(denX * denY);
}

/**
 * 두 배열의 Spearman(스피어먼) 순위 상관계수를 계산합니다.
 * @param {Array<number>} x - x축 값 배열 (예: RNA 발현량)
 * @param {Array<number>} y - y축 값 배열 (예: 단백질 발현량)
 * @returns {number} - Spearman 상관계수 rho (-1에서 1 사이)
 */
function calculateSpearman(x, y) {
  const n = x.length;
  if (n === 0 || n !== y.length) return 0;
  
  // 두 데이터를 순위값으로 변환
  const rankX = getRanks(x);
  const rankY = getRanks(y);
  
  // 순위 값들을 대상으로 피어슨 상관계수를 계산하는 것이 스피어먼 공식의 정의입니다.
  return calculatePearson(rankX, rankY);
}

/**
 * 상관계수 r과 샘플 수 n을 바탕으로 Student's t-distribution을 활용하여
 * 통계적 유의성 확률인 p-value를 근사 계산합니다.
 * @param {number} r - 상관계수 (-1 ~ 1)
 * @param {number} n - 샘플 개수
 * @returns {number} - p-value (0 ~ 1)
 */
function calculatePValue(r, n) {
  if (n <= 2) return 1.0;
  if (Math.abs(r) >= 1.0) return 0.0;
  
  // t-통계량 계산
  const t = r * Math.sqrt((n - 2) / (1 - r * r));
  const df = n - 2; // 자유도 (Degrees of freedom)
  
  // t-분포의 꼬리 면적(p-value)을 근사하기 위한 알고리즘 (정밀 근사식)
  const x = df / (df + t * t);
  
  // 자유도에 따른 베타 분포 불완전 적분 근사 구현
  let p = 0;
  if (df % 2 === 0) {
    let sum = 1;
    let term = 1;
    const limit = df / 2 - 1;
    for (let i = 1; i <= limit; i++) {
      term = term * (2 * i - 1) / (2 * i) * (1 - x);
      sum += term;
    }
    p = Math.sqrt(x) * sum;
  } else {
    let sum = 1;
    let term = 1;
    const limit = (df - 3) / 2;
    for (let i = 1; i <= limit; i++) {
      term = term * (2 * i) / (2 * i + 1) * (1 - x);
      sum += term;
    }
    const theta = Math.atan(Math.sqrt((1 - x) / x));
    p = 1 - (2 / Math.PI) * (theta + Math.sqrt(x * (1 - x)) * sum);
  }
  
  // 양측 검정(Two-tailed test)이므로 1 - p 반환 (p값 조절)
  return Math.max(0, Math.min(1, p));
}

// 3. 파일 로딩 및 파싱 엔진

/**
 * 내장된 기본 파일(rna_counts.csv, protein_abundance.csv) 및 기작 데이터(biological_pathways.json)를
 * 서버(Vercel 서버)로부터 비동기로 fetch하여 애플리케이션에 로드합니다.
 */
// [CORS Fallback용 하드코딩된 기본 데이터 정의]
const fallbackData = {
  rnaCSV: `Gene,Sample_01,Sample_02,Sample_03,Sample_04,Sample_05
TP53,12.5,14.2,11.8,15.1,13.0
BRCA1,8.4,9.1,7.9,10.2,8.8
EGFR,25.3,22.1,28.4,20.2,24.0
MYC,18.9,19.5,17.2,21.0,18.5
GAPDH,50.2,52.4,49.8,51.1,50.7`,
  
  proteinCSV: `Gene,Sample_01,Sample_02,Sample_03,Sample_04,Sample_05
TP53,1.2,1.5,1.1,1.7,1.3
BRCA1,0.8,0.9,0.7,1.1,0.8
EGFR,3.1,2.8,3.5,2.5,3.0
MYC,2.1,2.4,1.9,2.8,2.2
GAPDH,5.0,5.2,4.9,5.1,5.0`,
  
  pathways: {
    "TP53": {
      "gene": "TP53",
      "fullName": "Tumor Protein p53",
      "category": "암 억제 유전자 (Tumor Suppressor)",
      "keggPathways": [{ "id": "hsa04115", "name": "p53 signaling pathway (p53 신호 전달 경로)" }],
      "summary": "p53 단백질을 암호화하는 TP53 유전자는 '게놈의 수호자'로 잘 알려져 있습니다. 스트레스 신호를 받으면 p53이 즉각 활성화되어 유전자 전사를 조절합니다.",
      "mechanisms": [
        "세포 주기 정지(Cell Cycle Arrest): DNA 복구 시간 확보",
        "세포 노화(Senescence): 영구 성장 정지 상태 유도",
        "세포 사멸(Apoptosis): 극심한 손상 시 사멸 유도"
      ],
      "pubmedCitations": "PubMed에서 'TP53 tumor suppressor mechanisms'를 검색해 항암 신약 연구 동향을 확인하세요."
    },
    "BRCA1": {
      "gene": "BRCA1",
      "fullName": "Breast Cancer Susceptibility Gene 1",
      "category": "암 억제 및 유전자 복구 (DNA Repair)",
      "keggPathways": [{ "id": "hsa03440", "name": "Homologous recombination (상동 재조합 복구 경로)" }],
      "summary": "BRCA1은 유전체 안정성을 유지하는 데 필수적인 다기능 암 억제 단백질입니다. 특히 DNA 이중나선 절단의 정확한 복구를 유도합니다.",
      "mechanisms": [
        "상동 재조합 복구(Homologous Recombination) 매개",
        "게놈 감시 복합체(BASC) 활성화",
        "세포 주기 검문소 제어"
      ],
      "pubmedCitations": "PubMed에서 'BRCA1 homologous recombination pathway'를 검색해 PARP 저해제 작용 원리를 알아보세요."
    },
    "EGFR": {
      "gene": "EGFR",
      "fullName": "Epidermal Growth Factor Receptor (ErbB-1)",
      "category": "세포 성장 수용체 (Oncogene)",
      "keggPathways": [{ "id": "hsa04012", "name": "ErbB signaling pathway (ErbB 신호 전달 경로)" }],
      "summary": "EGFR은 세포막 관통 수용체로 세포 분화와 증식을 조절하지만, 다양한 암종에서 활성화되어 암을 유발합니다.",
      "mechanisms": [
        "성장 신호 전달: MAPK, PI3K-Akt 등 자극",
        "세포 이동 및 침윤 촉진",
        "표적 치료제 내성 유도 (T790M 돌연변이 등)"
      ],
      "pubmedCitations": "PubMed에서 'EGFR tyrosine kinase inhibitor resistance'를 검색해 내성 극복 연구를 확인해 보세요."
    },
    "MYC": {
      "gene": "MYC",
      "fullName": "Proto-oncogene c-Myc",
      "category": "전사 인자 및 발암 유전자 (Oncogene)",
      "keggPathways": [{ "id": "hsa05230", "name": "Central carbon metabolism in cancer (암의 탄소 대사 경로)" }],
      "summary": "MYC은 세포 증식과 대사 등 게놈 전체 수준의 전사를 총괄하는 마스터 전사 인자로 암세포에서 과발현됩니다.",
      "mechanisms": [
        "MAX 단백질과의 결합 및 E-box 전사 촉진",
        "암세포 대사 리프로그래밍(Warburg Effect) 유도",
        "면역 세포 공격 회피 유도 (PD-L1 등)"
      ],
      "pubmedCitations": "PubMed에서 'MYC oncogene cancer metabolism'을 검색해 암 대사 표적 치료 조사를 확인해 보세요."
    },
    "GAPDH": {
      "gene": "GAPDH",
      "fullName": "Glyceraldehyde-3-Phosphate Dehydrogenase",
      "category": "대사 효소 및 하우스키핑 유전자",
      "keggPathways": [{ "id": "hsa00010", "name": "Glycolysis / Gluconeogenesis (당해 작용)" }],
      "summary": "GAPDH는 당해 작용의 핵심 효소로 하우스키핑 유전자로 쓰이나, 암세포에서는 에너지 획득을 극대화하기 위해 다량 발현됩니다.",
      "mechanisms": [
        "당해 작용 매개 및 NADH 생성",
        "핵 내 이동을 통한 전사 및 DNA 복구 조절",
        "상피-간엽 이행(EMT) 활성화를 통한 전이 촉진"
      ],
      "pubmedCitations": "PubMed에서 'GAPDH moonlighting functions cancer'를 검색해 세포질 밖에서의 복합 기능을 찾아보세요."
    }
  }
};

async function loadDefaultData() {
  try {
    // 3가지 자원을 비동기로 동시에 요청
    const [rnaRes, proteinRes, pathwaysRes] = await Promise.all([
      fetch('rna_counts.csv'),
      fetch('protein_abundance.csv'),
      fetch('biological_pathways.json')
    ]);

    if (!rnaRes.ok || !proteinRes.ok || !pathwaysRes.ok) {
      throw new Error("서버에서 필수 분석 데이터를 읽어오는 데 실패했습니다.");
    }

    const rnaText = await rnaRes.text();
    const proteinText = await proteinRes.text();
    state.biologicalPathways = await pathwaysRes.json();

    // PapaParse를 사용하여 CSV 파싱
    state.rnaRawData = parseCSV(rnaText);
    state.proteinRawData = parseCSV(proteinText);

    console.log("기본 데이터 및 기작 사전 로딩 성공!");
    runOmicsAnalysis();
  } catch (error) {
    // 로컬 file:/// 실행 시 CORS 에러 발생 등에 대비한 Fallback 로직 작동
    console.warn("로컬 환경(CORS 제한) 또는 서버 에러로 인해 기본 하드코딩 데이터로 폴백을 수행합니다.", error);
    
    state.biologicalPathways = fallbackData.pathways;
    state.rnaRawData = parseCSV(fallbackData.rnaCSV);
    state.proteinRawData = parseCSV(fallbackData.proteinCSV);
    
    console.log("로컬 Fallback 데이터 로딩 성공!");
    runOmicsAnalysis();
  }
}

/**
 * CSV 텍스트를 파싱하여 키-값 형태의 데이터프레임 형식으로 변환합니다.
 * @param {string} csvText - CSV 원본 텍스트
 * @returns {Object} - { '유전자명': [샘플1값, 샘플2값...] } 구조 및 샘플 목록
 */
function parseCSV(csvText) {
  const parsed = Papa.parse(csvText.trim(), {
    header: true,
    dynamicTyping: true,
    skipEmptyLines: true
  });
  
  if (parsed.errors.length > 0) {
    console.warn("CSV 파싱 경고:", parsed.errors);
  }

  const data = parsed.data;
  const samples = Object.keys(data[0]).filter(k => k !== 'Gene');
  
  const geneMap = {};
  data.forEach(row => {
    const gene = row.Gene;
    if (gene) {
      geneMap[gene] = samples.map(s => Number(row[s]));
    }
  });

  return { geneMap, samples };
}

// 4. 통합 분석 코어 실행 로직

/**
 * 현재 메모리에 올라온 rnaRawData와 proteinRawData를 통합하여
 * 교집합 유전자를 검출하고 피어슨/스피어먼 상관분석을 실행합니다.
 */
function runOmicsAnalysis() {
  const rnaGenes = Object.keys(state.rnaRawData.geneMap);
  const proteinGenes = Object.keys(state.proteinRawData.geneMap);
  
  // 두 데이터셋에 공통으로 존재하는 유전자(Intersection) 추출
  const commonGenes = rnaGenes.filter(g => proteinGenes.includes(g));
  
  if (commonGenes.length === 0) {
    alert("분석 오류: 두 파일 사이에 공통된 유전자명(Gene 컬럼 기준)이 존재하지 않습니다.");
    return;
  }

  const samples = state.rnaRawData.samples;
  const sampleCount = samples.length;
  
  state.analysisResults = commonGenes.map(gene => {
    const rnaVals = state.rnaRawData.geneMap[gene];
    const proteinVals = state.proteinRawData.geneMap[gene];
    
    // 상관분석 실행
    const pearson = calculatePearson(rnaVals, proteinVals);
    const spearman = calculateSpearman(rnaVals, proteinVals);
    
    // 스피어먼 상관계수를 기준으로 p-value 계산
    const pVal = calculatePValue(spearman, sampleCount);

    return {
      gene,
      rnaValues: rnaVals,
      proteinValues: proteinVals,
      samples,
      pearsonCorr: pearson,
      spearmanCorr: spearman,
      pValue: pVal
    };
  });

  // 상관관계(Spearman)가 강력한 유전자가 상단에 오도록 내림차순 정렬
  state.analysisResults.sort((a, b) => b.spearmanCorr - a.spearmanCorr);

  // 대시보드 뷰 갱신
  updateDashboardView();
  
  // 리스트의 첫 번째 유전자를 기본 선택 처리
  if (state.analysisResults.length > 0) {
    selectGene(state.analysisResults[0].gene);
  }
}

// 5. 프론트엔드 UI 렌더링 및 차트 제어

/**
 * 상관분석이 완료된 상태 데이터를 가지고 UI 테이블 및 통계 배지를 업데이트합니다.
 */
function updateDashboardView() {
  // 1) 유전자 개수 업데이트
  const countBadge = document.getElementById('gene-count');
  countBadge.textContent = `${state.analysisResults.length} Genes`;

  // 2) 테이블 본문 채우기
  const tableBody = document.getElementById('gene-table-body');
  tableBody.innerHTML = '';

  state.analysisResults.forEach(item => {
    const tr = document.createElement('tr');
    tr.id = `row-${item.gene}`;
    tr.innerHTML = `
      <td><strong>${item.gene}</strong></td>
      <td class="${item.spearmanCorr > 0.7 ? 'text-positive' : item.spearmanCorr < -0.7 ? 'text-negative' : ''}">
        ${item.spearmanCorr.toFixed(3)}
      </td>
      <td>${item.pearsonCorr.toFixed(3)}</td>
      <td class="text-muted">${item.pValue < 0.05 ? '<span class="sig-star">★</span> ' + item.pValue.toFixed(4) : item.pValue.toFixed(4)}</td>
    `;
    
    // 유전자 행 클릭 이벤트
    tr.addEventListener('click', () => {
      selectGene(item.gene);
    });

    tableBody.appendChild(tr);
  });

  // 3) 전체 상관계수 랭킹 비교 차트 그리기 (하단 패널)
  renderRankChart();
}

/**
 * 특정 유전자를 선택했을 때 세부 차트와 우측 생물학적 기작 정보를 갱신합니다.
 * @param {string} geneName - 선택된 유전자명
 */
function selectGene(geneName) {
  state.selectedGene = geneName;

  // 테이블 내 선택 스타일 토글
  const rows = document.querySelectorAll('#gene-table-body tr');
  rows.forEach(r => r.classList.remove('selected'));
  
  const selectedRow = document.getElementById(`row-${geneName}`);
  if (selectedRow) {
    selectedRow.classList.add('selected');
  }

  // 데이터 찾기
  const geneData = state.analysisResults.find(d => d.gene === geneName);
  if (!geneData) return;

  // 1) 중앙 상단 듀얼축 차트 업데이트
  renderDualAxisChart(geneData);

  // 2) 우측 AI 생물학적 기작 패널 업데이트
  updateMechanismPanel(geneName);

  // 3) 랭킹 바 차트 강조 갱신 (선택된 유전자 하이라이트)
  if (state.charts.rankBar) {
    const theme = getChartThemeColors();
    // 바 색상을 선택된 유전자 기준으로 즉시 재계산하여 업데이트
    const sortedData = [...state.analysisResults].reverse();
    state.charts.rankBar.data.datasets[0].backgroundColor = sortedData.map(d =>
      d.gene === geneName ? theme.barSelectedBg : theme.barDefaultBg
    );
    state.charts.rankBar.data.datasets[0].borderColor = sortedData.map(d =>
      d.gene === geneName ? theme.barSelectedBorder : theme.barDefaultBorder
    );
    state.charts.rankBar.update();
  }

  // 4) [추가 기능 ④] 산점도 차트 갱신 (현재 탭이 scatter일 때만 즉시 렌더링)
  renderScatterChart(geneData);
}

/**
 * 현재 화면 테마(다크/라이트 모드)에 맞는 Chart.js 색상 팔레트를 반환합니다.
 * @returns {Object} - 차트 축, 격자, 툴팁, 막대 색상 객체
 */
function getChartThemeColors() {
  const isLight = document.body.classList.contains('light-mode');
  return {
    tickColor: isLight ? '#475569' : '#94a3b8',
    gridColor: isLight ? 'rgba(15, 23, 42, 0.08)' : 'rgba(255, 255, 255, 0.05)',
    tooltipBg: isLight ? 'rgba(255, 255, 255, 0.96)' : 'rgba(15, 23, 42, 0.9)',
    tooltipText: isLight ? '#0f172a' : '#f8fafc',
    tooltipBorder: isLight ? 'rgba(15, 23, 42, 0.15)' : 'rgba(255, 255, 255, 0.1)',
    rnaColor: isLight ? 'rgb(225, 76, 30)' : 'rgb(255, 100, 60)',
    proteinColor: isLight ? 'rgb(12, 138, 175)' : 'rgb(0, 220, 255)',
    barSelectedBg: isLight ? 'rgba(126, 34, 206, 0.85)' : 'rgba(168, 85, 247, 0.8)',
    barSelectedBorder: isLight ? 'rgb(126, 34, 206)' : 'rgb(168, 85, 247)',
    barDefaultBg: isLight ? 'rgba(14, 165, 233, 0.45)' : 'rgba(0, 220, 255, 0.4)',
    barDefaultBorder: isLight ? 'rgba(2, 132, 199, 0.85)' : 'rgba(0, 220, 255, 0.8)'
  };
}

/**
 * Chart.js를 사용해 좌축(RNA)과 우축(Protein)의 척도가 다른 데이터를 한 차트에 미려하게 그립니다.
 * @param {Object} data - 특정 유전자의 분석 데이터
 */
function renderDualAxisChart(data) {
  const ctx = document.getElementById('chart-dual-axis').getContext('2d');
  const theme = getChartThemeColors();
  
  // 기존 차트가 존재하면 먼저 제거 (Chart.js 충돌 방지)
  if (state.charts.dualAxis) {
    state.charts.dualAxis.destroy();
  }

  document.getElementById('selected-gene-title').textContent = `${data.gene} 오믹스 동향 분석 (상관계수: ${data.spearmanCorr.toFixed(3)})`;

  // 미려한 그라데이션 광원 효과 형성
  const rnaGradient = ctx.createLinearGradient(0, 0, 0, 300);
  rnaGradient.addColorStop(0, 'rgba(255, 100, 60, 0.35)');
  rnaGradient.addColorStop(1, 'rgba(255, 100, 60, 0.0)');

  const proteinGradient = ctx.createLinearGradient(0, 0, 0, 300);
  proteinGradient.addColorStop(0, 'rgba(0, 220, 255, 0.35)');
  proteinGradient.addColorStop(1, 'rgba(0, 220, 255, 0.0)');

  state.charts.dualAxis = new Chart(ctx, {
    type: 'line',
    data: {
      labels: data.samples,
      datasets: [
        {
          label: 'RNA-seq Counts (좌축)',
          data: data.rnaValues,
          borderColor: theme.rnaColor,
          backgroundColor: rnaGradient,
          borderWidth: 3,
          pointBackgroundColor: theme.rnaColor,
          pointHoverRadius: 7,
          fill: true,
          yAxisID: 'y-rna',
          tension: 0.35 // 부드러운 곡선 효과
        },
        {
          label: 'Protein Abundance (우축)',
          data: data.proteinValues,
          borderColor: theme.proteinColor,
          backgroundColor: proteinGradient,
          borderWidth: 3,
          pointBackgroundColor: theme.proteinColor,
          pointHoverRadius: 7,
          fill: true,
          yAxisID: 'y-protein',
          tension: 0.35
        }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      plugins: {
        legend: {
          display: false // 커스텀 레전드로 대체했으므로 기본 레전드는 숨김
        },
        tooltip: {
          mode: 'index',
          intersect: false,
          padding: 12,
          backgroundColor: theme.tooltipBg,
          titleColor: theme.tooltipText,
          bodyColor: theme.tooltipText,
          titleFont: { size: 13, family: 'Outfit' },
          bodyFont: { size: 12, family: 'Inter' },
          borderColor: theme.tooltipBorder,
          borderWidth: 1
        }
      },
      scales: {
        x: {
          grid: { color: theme.gridColor },
          ticks: { color: theme.tickColor, font: { family: 'Inter', size: 11 } }
        },
        'y-rna': {
          type: 'linear',
          position: 'left',
          title: {
            display: true,
            text: 'RNA-seq Count',
            color: theme.rnaColor,
            font: { weight: 'bold', family: 'Inter' }
          },
          grid: { color: theme.gridColor },
          ticks: { color: theme.tickColor }
        },
        'y-protein': {
          type: 'linear',
          position: 'right',
          title: {
            display: true,
            text: 'Protein Abundance',
            color: theme.proteinColor,
            font: { weight: 'bold', family: 'Inter' }
          },
          grid: { drawOnChartArea: false }, // 격자선이 겹치지 않게 우측 축은 그리지 않음
          ticks: { color: theme.tickColor }
        }
      }
    }
  });
}

/**
 * 전체 유전자들의 상관계수를 수평 바 차트로 랭킹 시각화합니다.
 */
function renderRankChart() {
  const ctx = document.getElementById('chart-rank-bar').getContext('2d');
  const theme = getChartThemeColors();
  
  if (state.charts.rankBar) {
    state.charts.rankBar.destroy();
  }

  const sortedData = [...state.analysisResults].reverse(); // 낮은 순서부터 차트 아래에서 위로 배치
  const labels = sortedData.map(d => d.gene);
  const coefficients = sortedData.map(d => d.spearmanCorr);

  state.charts.rankBar = new Chart(ctx, {
    type: 'bar',
    data: {
      labels: labels,
      datasets: [{
        label: 'Spearman correlation (ρ)',
        data: coefficients,
        borderWidth: 1,
        borderRadius: 5,
        // 현재 선택된 유전자만 보라색 톤으로 강조하고 나머지는 하늘색 투명 톤으로 색상 배정
        backgroundColor: sortedData.map(d => 
          d.gene === state.selectedGene ? theme.barSelectedBg : theme.barDefaultBg
        ),
        borderColor: sortedData.map(d => 
          d.gene === state.selectedGene ? theme.barSelectedBorder : theme.barDefaultBorder
        )
      }]
    },
    options: {
      indexAxis: 'y', // 수평 바 차트 설정
      responsive: true,
      maintainAspectRatio: false,
      plugins: {
        legend: { display: false },
        tooltip: {
          backgroundColor: theme.tooltipBg,
          titleColor: theme.tooltipText,
          bodyColor: theme.tooltipText,
          borderColor: theme.tooltipBorder,
          borderWidth: 1
        }
      },
      scales: {
        x: {
          min: -1.0,
          max: 1.0,
          grid: { color: theme.gridColor },
          ticks: { color: theme.tickColor },
          title: { display: true, text: '상관계수 (r)', color: theme.tickColor }
        },
        y: {
          grid: { display: false },
          ticks: { 
            color: theme.tickColor,
            font: { weight: 'bold', family: 'Outfit' } 
          }
        }
      }
    }
  });
}

/**
 * 우측 패널의 AI 생물학적 기작(Pathway, PubMed 팁) 카드 콘텐츠를 갱신합니다.
 * @param {string} geneName - 선택된 유전자명
 */
function updateMechanismPanel(geneName) {
  // DOM 요소 취득
  const bioName = document.getElementById('bio-gene-name');
  const bioCategory = document.getElementById('bio-gene-category');
  const bioFullName = document.getElementById('bio-gene-fullname');
  const keggBadges = document.getElementById('bio-kegg-badges');
  const mechanismsList = document.getElementById('bio-mechanisms-list');
  const pubmedCitations = document.getElementById('bio-pubmed-citations');
  
  // 링크 버튼 취득
  const linkPubmed = document.getElementById('link-pubmed-search');
  const linkKegg = document.getElementById('link-kegg-search');

  // JSON에 관련 기작 정보가 보관되어 있는지 확인
  const pathwayInfo = state.biologicalPathways && state.biologicalPathways[geneName];

  // 만약 사전에 탐색된 정보가 없는 신규 유전자(사용자가 신규 업로드한 경우) 대응용 대체 데이터 생성
  const info = pathwayInfo || {
    gene: geneName,
    fullName: `${geneName} Gene (Custom Upload)`,
    category: "임의 분석 대상 유전자",
    keggPathways: [{ id: "hsa05200", name: "Pathways in cancer" }],
    summary: `이 유전자(${geneName})는 업로드된 오믹스 분석 결과에서 상관성이 도출된 새로운 타겟 유전자입니다. PubMed 및 KEGG 데이터베이스 조회를 통해 정확한 작용 분석이 요구됩니다.`,
    mechanisms: [
      "업로드된 오믹스 프로필에 의해 통계적 유의미성 검출",
      "유전체 발현과 단백질 풍부도 간의 매칭 상관관계 도출"
    ],
    pubmedCitations: "PubMed 데이터베이스에서 직접 이 새로운 유전자를 조사하여 암 유발성 혹은 대사 경로 조절 기작과의 연관성을 알아보십시오."
  };

  // 1) 텍스트 갱신 (부드러운 페이드 효과를 위해 잠시 투명하게 만들었다가 채움)
  const card = document.getElementById('mechanism-info-card');
  card.style.opacity = '0.3';
  card.style.transition = 'opacity 0.2s';
  
  setTimeout(() => {
    bioName.textContent = info.gene;
    bioCategory.textContent = info.category;
    bioFullName.textContent = info.fullName;
    
    // 2) KEGG 배지 생성
    keggBadges.innerHTML = '';
    info.keggPathways.forEach(p => {
      const badge = document.createElement('span');
      badge.className = 'kegg-badge';
      badge.innerHTML = `<i data-lucide="hash" style="width:12px;height:12px"></i> ${p.name} (${p.id})`;
      keggBadges.appendChild(badge);
    });

    // 3) 기작 리스트 생성
    mechanismsList.innerHTML = '';
    info.mechanisms.forEach(m => {
      const li = document.createElement('li');
      li.textContent = m;
      mechanismsList.appendChild(li);
    });

    // 4) PubMed 초록 요약문 채우기
    pubmedCitations.textContent = info.summary + " " + info.pubmedCitations;

    // 5) 외부 링크 활성화
    // PubMed 공식 검색 결과 쿼리 링크
    linkPubmed.href = `https://pubmed.ncbi.nlm.nih.gov/?term=${encodeURIComponent(geneName)}+AND+cancer+AND+mechanism`;
    
    // KEGG 공식 데이터베이스 내 해당 유전자 ID 상세 정보 링킹 (GAPDH의 경우 hsa:2597 과 같이 인간 엔트리로 링크)
    const geneKeggIdMap = { "TP53": "7157", "BRCA1": "672", "EGFR": "1956", "MYC": "4609", "GAPDH": "2597" };
    const keggId = geneKeggIdMap[geneName] || "";
    linkKegg.href = keggId ? `https://www.genome.jp/dbget-bin/www_bget?hsa:${keggId}` : `https://www.genome.jp/dbget-bin/www_bget?hsa05200`;

    // 아이콘 재렌더링
    lucide.createIcons();
    card.style.opacity = '1';
  }, 180);
}

// 6. 드래그 앤 드롭 및 파일 업로드 핸들링 (커스텀 데이터 지원)

/**
 * 드래그 앤 드롭 영역에 대한 파일 드래그 이벤트를 바인딩합니다.
 */
function initFileEvents() {
  const dropZones = {
    rna: {
      zone: document.getElementById('drop-rna'),
      fileInput: document.getElementById('file-rna'),
      storageKey: 'rnaRawData'
    },
    protein: {
      zone: document.getElementById('drop-protein'),
      fileInput: document.getElementById('file-protein'),
      storageKey: 'proteinRawData'
    }
  };

  Object.keys(dropZones).forEach(key => {
    const { zone, fileInput, storageKey } = dropZones[key];

    // 영역 클릭 시 파일 열기 창 강제 매핑
    zone.addEventListener('click', () => fileInput.click());

    // 파일 열기를 통해 선택했을 때 처리
    fileInput.addEventListener('change', (e) => {
      handleFileSelected(e.target.files[0], zone, storageKey);
    });

    // 드래그가 진입했을 때 스타일
    zone.addEventListener('dragover', (e) => {
      e.preventDefault();
      zone.classList.add('active');
    });

    // 드래그가 나갔을 때 스타일
    zone.addEventListener('dragleave', () => {
      zone.classList.remove('active');
    });

    // 파일이 드롭되었을 때 처리
    zone.addEventListener('drop', (e) => {
      e.preventDefault();
      zone.classList.remove('active');
      const file = e.dataTransfer.files[0];
      if (file) {
        fileInput.files = e.dataTransfer.files; // 인풋 동기화
        handleFileSelected(file, zone, storageKey);
      }
    });
  });

  // 분석 실행 버튼 이벤트
  const btnRun = document.getElementById('btn-run-analysis');
  btnRun.addEventListener('click', () => {
    runOmicsAnalysis();
    
    // 축하 팡파레 효과 (Canvas Confetti 폭죽!)
    confetti({
      particleCount: 150,
      spread: 80,
      origin: { y: 0.6 },
      colors: ['#a855f7', '#00dcff', '#ff643c', '#ffffff']
    });
  });

  // 데이터 리셋 버튼 이벤트
  const btnReset = document.getElementById('btn-reset-data');
  btnReset.addEventListener('click', () => {
    // 인풋 리셋
    document.getElementById('file-rna').value = '';
    document.getElementById('file-protein').value = '';
    
    // 드롭 영역 텍스트 복원
    document.querySelector('#drop-rna span').textContent = 'RNA CSV';
    document.querySelector('#drop-protein span').textContent = 'Protein CSV';
    
    // 분석 실행 버튼 다시 비활성화
    btnRun.disabled = true;

    // 초기 데이터 로딩 수행
    loadDefaultData();

    // 알림 효과
    confetti({
      particleCount: 40,
      angle: 60,
      spread: 55,
      origin: { x: 0 }
    });
    confetti({
      particleCount: 40,
      angle: 120,
      spread: 55,
      origin: { x: 1 }
    });
  });
}

/**
 * 사용자가 선택 또는 드롭한 CSV 파일을 읽고 유효성을 검사합니다.
 * @param {File} file - 업로드된 CSV 파일 객체
 * @param {HTMLElement} zone - 파일 드롭 영역 요소
 * @param {string} stateKey - 'rnaRawData' 또는 'proteinRawData'
 */
function handleFileSelected(file, zone, stateKey) {
  if (!file) return;

  if (!file.name.endsWith('.csv')) {
    alert("오직 .csv 확장자의 파일만 업로드할 수 있습니다.");
    return;
  }

  const reader = new FileReader();
  reader.onload = function(e) {
    const text = e.target.result;
    
    try {
      const parsedData = parseCSV(text);
      
      // 검증: Gene 컬럼이 포함되어 있는지 확인
      if (Object.keys(parsedData.geneMap).length === 0) {
        throw new Error("'Gene' 열을 찾을 수 없거나 데이터가 비어있습니다.");
      }

      // 상태에 저장
      state[stateKey] = parsedData;

      // 성공 시 드롭존 스타일링 변경 및 파일명 표시
      zone.querySelector('span').textContent = file.name;
      zone.style.borderColor = 'var(--color-success)';

      // 양쪽 파일이 모두 업로드되었는지 검사하여 '분석 실행' 버튼 제어
      const btnRun = document.getElementById('btn-run-analysis');
      if (state.rnaRawData && state.proteinRawData) {
        btnRun.disabled = false;
      }
    } catch (err) {
      alert(`파일 구조 오류: ${err.message}\nCSV 파일의 첫 행은 'Gene' 및 각 샘플 컬럼이름이어야 합니다.`);
      zone.querySelector('span').textContent = 'Error';
      zone.style.borderColor = 'var(--color-danger)';
    }
  };

  reader.readAsText(file);
}

// =========================================================
// [추가 기능 ④] 산점도(Scatter Plot) 차트 렌더링
// =========================================================
/**
 * 선택된 유전자에 대해 RNA 발현량(X)과 단백질 발현량(Y)을 산점도로 그리고
 * 선형 추세선(Trendline)도 함께 표시합니다.
 * @param {Object} data - 특정 유전자의 분석 데이터
 */
function renderScatterChart(data) {
  const canvas = document.getElementById('chart-scatter');
  if (!canvas) return;
  const ctx = canvas.getContext('2d');
  const theme = getChartThemeColors();

  if (state.charts.scatter) {
    state.charts.scatter.destroy();
  }

  // 산점도 데이터 포인트 구성 (x = RNA, y = Protein)
  const scatterPoints = data.rnaValues.map((rna, i) => ({
    x: rna,
    y: data.proteinValues[i]
  }));

  // Pearson 회귀선을 위한 최소자승법으로 기울기(slope)와 절편(intercept) 계산
  const n = data.rnaValues.length;
  const meanX = data.rnaValues.reduce((a, b) => a + b, 0) / n;
  const meanY = data.proteinValues.reduce((a, b) => a + b, 0) / n;
  let num = 0, den = 0;
  data.rnaValues.forEach((x, i) => {
    num += (x - meanX) * (data.proteinValues[i] - meanY);
    den += (x - meanX) ** 2;
  });
  const slope = den !== 0 ? num / den : 0;
  const intercept = meanY - slope * meanX;

  // 추세선의 시작과 끝 X 범위 계산
  const minX = Math.min(...data.rnaValues) * 0.92;
  const maxX = Math.max(...data.rnaValues) * 1.08;
  const trendlineData = [
    { x: minX, y: slope * minX + intercept },
    { x: maxX, y: slope * maxX + intercept }
  ];

  state.charts.scatter = new Chart(ctx, {
    data: {
      datasets: [
        {
          // 데이터 포인트
          type: 'scatter',
          label: `${data.gene} 샘플`,
          data: scatterPoints,
          backgroundColor: 'rgba(168, 85, 247, 0.75)',
          borderColor: 'rgb(168, 85, 247)',
          borderWidth: 1.5,
          pointRadius: 8,
          pointHoverRadius: 11
        },
        {
          // 선형 추세선
          type: 'line',
          label: '회귀 추세선',
          data: trendlineData,
          borderColor: theme.proteinColor,
          borderWidth: 2,
          borderDash: [6, 4], // 점선 스타일
          pointRadius: 0,      // 끝점 숨김
          tension: 0
        }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      plugins: {
        legend: { display: false },
        tooltip: {
          callbacks: {
            // 툴팁에 어느 샘플인지 표시
            label: (ctx) => {
              if (ctx.datasetIndex === 0) {
                const idx = ctx.dataIndex;
                return ` ${data.samples[idx]}: RNA=${data.rnaValues[idx]}, Protein=${data.proteinValues[idx]}`;
              }
              return null;
            }
          },
          backgroundColor: theme.tooltipBg,
          titleColor: theme.tooltipText,
          bodyColor: theme.tooltipText,
          bodyFont: { size: 12, family: 'Inter' },
          borderColor: theme.tooltipBorder,
          borderWidth: 1
        }
      },
      scales: {
        x: {
          title: {
            display: true,
            text: 'RNA-seq 발현량 (Count)',
            color: theme.rnaColor,
            font: { weight: 'bold', family: 'Inter', size: 11 }
          },
          grid: { color: theme.gridColor },
          ticks: { color: theme.tickColor }
        },
        y: {
          title: {
            display: true,
            text: '단백질 발현량 (Abundance)',
            color: theme.proteinColor,
            font: { weight: 'bold', family: 'Inter', size: 11 }
          },
          grid: { color: theme.gridColor },
          ticks: { color: theme.tickColor }
        }
      }
    }
  });
}

// =========================================================
// [추가 기능 ①] 퀵 스타트 가이드 모달 제어 로직
// =========================================================
/**
 * 처음 접속 시 자동으로 가이드 모달을 표시하고,
 * 닫기/시작 버튼 이벤트와 "다시 보지 않기" 체크박스를 관리합니다.
 */
function initGuideModal() {
  const overlay = document.getElementById('guide-modal-overlay');
  const btnClose = document.getElementById('btn-close-modal');
  const btnStart = document.getElementById('btn-start-analysis');
  const btnOpenGuide = document.getElementById('btn-open-guide');
  const chkDontShow = document.getElementById('chk-dont-show-again');

  // 사용자가 "다시 보지 않기"를 선택했으면 자동으로 숨김
  const dontShow = localStorage.getItem('multiomics_guide_hidden') === 'true';
  if (dontShow) {
    overlay.classList.add('hidden');
  }

  // 모달 닫기 함수
  const closeModal = () => {
    // 체크박스가 선택되어 있으면 localStorage에 기억
    if (chkDontShow.checked) {
      localStorage.setItem('multiomics_guide_hidden', 'true');
    }
    overlay.classList.add('hidden');
  };

  // X 버튼, 배경 클릭, 분석 시작하기 버튼 모두 닫기로 연결
  btnClose.addEventListener('click', closeModal);
  btnStart.addEventListener('click', closeModal);
  overlay.addEventListener('click', (e) => {
    if (e.target === overlay) closeModal();
  });

  // 헤더의 [사용 가이드] 버튼을 누르면 모달 다시 열기
  btnOpenGuide.addEventListener('click', () => {
    overlay.classList.remove('hidden');
  });
}

// =========================================================
// [추가 기능 ④] 하단 차트 탭(랭킹/산점도) 전환 로직
// =========================================================
/**
 * 하단 차트 영역의 탭 버튼 클릭 시 렌더링할 패널을 전환합니다.
 */
function initChartTabs() {
  const tabs = document.querySelectorAll('.chart-tab');
  const panelRank = document.getElementById('tab-panel-rank');
  const panelScatter = document.getElementById('tab-panel-scatter');

  tabs.forEach(tab => {
    tab.addEventListener('click', () => {
      // 모든 탭 비활성화 후 클릭된 탭만 활성화
      tabs.forEach(t => t.classList.remove('active'));
      tab.classList.add('active');

      const targetTab = tab.dataset.tab;

      if (targetTab === 'rank') {
        panelRank.style.display = 'block';
        panelScatter.style.display = 'none';
      } else if (targetTab === 'scatter') {
        panelRank.style.display = 'none';
        panelScatter.style.display = 'block';
        // 탭을 전환할 때 산점도가 캔버스 크기를 새로 계산하도록 강제 갱신
        if (state.charts.scatter) {
          state.charts.scatter.resize();
        } else if (state.selectedGene) {
          // 아직 산점도가 그려지지 않았다면 현재 선택된 유전자로 그리기
          const geneData = state.analysisResults.find(d => d.gene === state.selectedGene);
          if (geneData) renderScatterChart(geneData);
        }
      }
    });
  });
}

// =========================================================
// [추가 기능 ③] CSV 템플릿 다운로드 로직
// =========================================================
/**
 * 사용자가 커스텀 데이터 업로드 시 참고할 수 있는 CSV 양식 파일을
 * 브라우저를 통해 직접 다운로드할 수 있게 해줍니다.
 */
function initTemplateDownload() {
  // RNA-seq CSV 양식 내용
  const rnaTemplate = `Gene,Sample_01,Sample_02,Sample_03,Sample_04,Sample_05
GENE_A,12.5,14.2,11.8,15.1,13.0
GENE_B,8.4,9.1,7.9,10.2,8.8
GENE_C,25.3,22.1,28.4,20.2,24.0`;

  // Protein CSV 양식 내용
  const proteinTemplate = `Gene,Sample_01,Sample_02,Sample_03,Sample_04,Sample_05
GENE_A,1.2,1.5,1.1,1.7,1.3
GENE_B,0.8,0.9,0.7,1.1,0.8
GENE_C,3.1,2.8,3.5,2.5,3.0`;

  /**
   * 텍스트 내용을 파일로 다운로드하는 헬퍼 함수입니다.
   * 브라우저의 임시 a 태그를 생성해 클릭하는 방식으로 구현됩니다.
   * @param {string} content - CSV 파일 내용
   * @param {string} filename - 다운로드될 파일 이름
   */
  function downloadCSV(content, filename) {
    const blob = new Blob([content], { type: 'text/csv;charset=utf-8;' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click(); // 클릭하여 다운로드 트리거
    document.body.removeChild(a);
    URL.revokeObjectURL(url); // 메모리 해제
  }

  document.getElementById('btn-dl-rna-template').addEventListener('click', () => {
    downloadCSV(rnaTemplate, 'rna_counts_template.csv');
  });

  document.getElementById('btn-dl-protein-template').addEventListener('click', () => {
    downloadCSV(proteinTemplate, 'protein_abundance_template.csv');
  });
}

// =========================================================
// [추가 기능 ⑤] 다크 모드 / 밝은 모드(라이트 모드) 테마 전환
// =========================================================
/**
 * 상단 헤더의 테마 전환 버튼을 초기화하고, 클릭 시 테마와 Chart.js 색상을 함께 전환합니다.
 */
function initThemeToggle() {
  const btnTheme = document.getElementById('btn-theme-toggle');
  if (!btnTheme) return;

  // 버튼 아이콘과 라벨을 현재 테마에 맞게 갱신하는 헬퍼 함수
  const updateThemeButton = (isLight) => {
    btnTheme.innerHTML = isLight
      ? '<i data-lucide="moon"></i><span>다크 모드</span>'
      : '<i data-lucide="sun"></i><span>라이트 모드</span>';
    lucide.createIcons();
  };

  // 저장된 테마 불러오기 (기본값: 다크 모드)
  const savedTheme = localStorage.getItem('multiomics_theme');
  const initialIsLight = savedTheme === 'light';
  if (initialIsLight) {
    document.body.classList.add('light-mode');
  }
  updateThemeButton(initialIsLight);

  // 버튼 클릭 시 테마 전환 및 차트 재렌더링
  btnTheme.addEventListener('click', () => {
    const isLight = document.body.classList.toggle('light-mode');
    localStorage.setItem('multiomics_theme', isLight ? 'light' : 'dark');
    updateThemeButton(isLight);

    // 차트 축/눈금/격자선 색상을 새 테마에 맞춰 즉시 재그리기
    if (state.analysisResults.length > 0) {
      renderRankChart();
      const currentGeneData = state.analysisResults.find(d => d.gene === state.selectedGene);
      if (currentGeneData) {
        renderDualAxisChart(currentGeneData);
        renderScatterChart(currentGeneData);
      }
    }
  });
}

// 7. 애플리케이션 엔트리 포인트 (초기화)
window.addEventListener('DOMContentLoaded', () => {
  // 1) [추가 기능 ⑤] 저장된 화면 테마 적용 및 아이콘 생성
  initThemeToggle();

  // 2) SVG 아이콘 생성
  lucide.createIcons();

  // 3) 파일 이벤트 핸들러 활성화
  initFileEvents();

  // 4) [추가 기능 ①] 퀵 스타트 가이드 모달 초기화
  initGuideModal();

  // 5) [추가 기능 ④] 하단 차트 탭 전환 초기화
  initChartTabs();

  // 6) [추가 기능 ③] CSV 템플릿 다운로드 버튼 초기화
  initTemplateDownload();

  // 7) 서버로부터 기본 데이터셋 로드 후 자동 분석 시작
  loadDefaultData();
});
