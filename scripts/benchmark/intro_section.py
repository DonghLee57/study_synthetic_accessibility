"""Introduction Tab Builder (``소개``) for SAPIENS.

Generates the standalone HTML content for the model introduction tab
(``#tab-content-intro``, button label ``소개``), documenting the official
model name ``SAPIENS``, its full name, Latin etymology, and v3 decoupled
2-Track scoring & uMLIP risk-flag architecture.
"""

from __future__ import annotations


def build_intro_html() -> str:
    """Build the ``소개`` tab HTML fragment for SAPIENS identity, etymology, and architecture."""
    return """
      <section class="card" style="background:linear-gradient(135deg, #f8fafc 0%, #eff6ff 100%); border:1px solid #bfdbfe; margin-bottom:18px;">
        <div style="display:flex; flex-wrap:wrap; justify-content:space-between; align-items:center; gap:16px;">
          <div style="flex:1 1 540px;">
            <h2 style="margin:0 0 8px 0; font-size:1.75rem; font-weight:800; color:#0f172a; letter-spacing:-0.02em;">
              SAPIENS
            </h2>
            <p style="margin:0 0 10px 0; font-size:1.02rem; font-weight:700; color:#0369a1; font-family:'JetBrains Mono', monospace;">
              Synthetic Accessibility of Precursors and Inhibitors Extended to Novel Species
            </p>
            <p style="margin:0; font-size:0.9rem; color:#334155; line-height:1.7;">
              <strong>SAPIENS</strong>는 반도체 박막 증착용 <strong>ALD/CVD 프리커서</strong>(전이금속 및 주족·준금속 포함)와
              선택적 원자층 증착용 <strong>AS-ALD 인히비터</strong>의 합성 가능성을 평가하고, 이를 미지 원소·신규 생성 후보
              (<strong>Novel Species</strong>)로 외삽 확장하기 위해 설계된
              <strong>물리·화학 정보학 통합 평가 모델</strong>입니다.
            </p>
          </div>
          <div style="flex:0 0 auto; min-width:250px; background:#ffffff; border:1px solid #cbd5e1; border-radius:10px; padding:14px 16px; display:flex; align-items:center; align-self:center;">
            <ul style="margin:0; padding-left:18px; font-size:0.84rem; color:#1e293b; line-height:1.75;">
              <li><strong>공식 명칭:</strong> SAPIENS</li>
              <li><strong>평가 대상:</strong> 프리커서 · 인히비터 · 신규 화학종</li>
              <li><strong>점수 범위:</strong> 1.0 (용이) ~ 10.0 (난해)</li>
              <li><strong>합성 판정:</strong> Track 1 $\\le 4.0$ &amp; 화학·배위 게이트</li>
            </ul>
          </div>
        </div>
      </section>

      <section class="card" style="margin-bottom:18px;">
        <h3 style="margin:0 0 12px 0; font-size:1.12rem; font-weight:800; color:#0f172a;">
          1. 철자 구성 (Acronym Breakdown)
        </h3>
        <p style="margin:0 0 14px 0; font-size:0.88rem; color:#475569; line-height:1.65;">
          <strong>SAPIENS</strong>의 일곱 글자는 반도체 공정 물질의 합성 가능성 평가에서 출발하여 신규 후보 화학종으로 외삽하는 본 연구의 5대 핵심 축을 간결하게 담고 있습니다.
        </p>
        <div style="display:grid; grid-template-columns:repeat(auto-fit, minmax(175px, 1fr)); gap:12px;">
          <div style="background:#eff6ff; border:1px solid #bfdbfe; border-radius:10px; padding:14px;">
            <div style="font-size:1.25rem; font-weight:800; color:#1d4ed8; font-family:'JetBrains Mono', monospace;">SA</div>
            <div style="font-size:0.88rem; font-weight:700; color:#0f172a; margin:4px 0;">Synthetic Accessibility</div>
            <div style="font-size:0.81rem; color:#475569; line-height:1.6;">
              분자 조각 빈도와 프로리간드 분리(<code>ligand_sa</code>)를 바탕으로 한 정량적 합성 난이도 평가 체계
            </div>
          </div>
          <div style="background:#f0fdfa; border:1px solid #99f6e4; border-radius:10px; padding:14px;">
            <div style="font-size:1.25rem; font-weight:800; color:#0f766e; font-family:'JetBrains Mono', monospace;">P</div>
            <div style="font-size:0.88rem; font-weight:700; color:#0f172a; margin:4px 0;">Precursors</div>
            <div style="font-size:0.81rem; color:#475569; line-height:1.6;">
              Hf, Zr, Ti 등 전이금속과 Si, Ge, Al, B 등 주족·준금속을 아우르는 반도체 ALD/CVD 프리커서
            </div>
          </div>
          <div style="background:#fefce8; border:1px solid #fde68a; border-radius:10px; padding:14px;">
            <div style="font-size:1.25rem; font-weight:800; color:#b45309; font-family:'JetBrains Mono', monospace;">I</div>
            <div style="font-size:0.88rem; font-weight:700; color:#0f172a; margin:4px 0;">Inhibitors</div>
            <div style="font-size:0.81rem; color:#475569; line-height:1.6;">
              영역 선택적 원자층 증착(AS-ALD)에서 특정 표면을 패시베이션하는 유기·규소 표면 차단제
            </div>
          </div>
          <div style="background:#f5f3ff; border:1px solid #ddd6fe; border-radius:10px; padding:14px;">
            <div style="font-size:1.25rem; font-weight:800; color:#6d28d9; font-family:'JetBrains Mono', monospace;">E</div>
            <div style="font-size:0.88rem; font-weight:700; color:#0f172a; margin:4px 0;">Extended</div>
            <div style="font-size:0.81rem; color:#475569; line-height:1.6;">
              의약화학 중심 기존 SA 모델의 한계를 넘어 주기율표 전 원소 물리·배위 법칙으로 외삽 확장
            </div>
          </div>
          <div style="background:#f8fafc; border:1px solid #cbd5e1; border-radius:10px; padding:14px;">
            <div style="font-size:1.25rem; font-weight:800; color:#334155; font-family:'JetBrains Mono', monospace;">NS</div>
            <div style="font-size:0.88rem; font-weight:700; color:#0f172a; margin:4px 0;">Novel Species</div>
            <div style="font-size:0.81rem; color:#475569; line-height:1.6;">
              생성 모델(De Novo) 및 특허·문헌 탐색이 제안하는 미지 원소·신규 무기·유기금속 후보 화학종
            </div>
          </div>
        </div>
      </section>

      <section class="card" style="margin-bottom:18px;">
        <h3 style="margin:0 0 10px 0; font-size:1.12rem; font-weight:800; color:#0f172a;">
          2. 어원 및 명명 철학 (Etymology &amp; Rationale)
        </h3>
        <div style="display:grid; grid-template-columns:repeat(auto-fit, minmax(290px, 1fr)); gap:14px; align-items:stretch;">
          <div style="background:#f8fafc; border:1px solid #e2e8f0; border-radius:10px; padding:16px;">
            <div style="font-size:0.78rem; font-weight:700; color:#0369a1; margin-bottom:6px;">라틴어 어원</div>
            <p style="margin:0 0 8px 0; font-size:0.9rem; color:#0f172a; line-height:1.7;">
              <strong>SAPIENS</strong>는 <em>Homo sapiens</em>의 어원인 라틴어 동사
              <strong><em>sapere</em></strong> (알다, 통찰하다, 분별하다)의 현재분사형
              <strong><em>sapiens</em></strong>(&ldquo;지혜로운, 분별하는, 통찰하는&rdquo;)과 철자가 일치합니다.
            </p>
            <p style="margin:0; font-size:0.84rem; color:#475569; line-height:1.65;">
              단순히 유기 데이터셋 빈도표만 기계적으로 조회하는 수준을 넘어, 화학적 합성 경로와 3D 물리적 안정성을 함께 읽어내어
              신규 후보 물질의 옥석을 <strong>분별한다</strong>는 모델의 지향점을 담았습니다.
            </p>
          </div>
          <div style="background:#f8fafc; border:1px solid #e2e8f0; border-radius:10px; padding:16px;">
            <div style="font-size:0.78rem; font-weight:700; color:#0f766e; margin-bottom:6px;">설계 일관성 (v3 판정·플래그 분리)</div>
            <p style="margin:0 0 8px 0; font-size:0.9rem; color:#0f172a; line-height:1.7;">
              기존 2D 유기 SA 모델들은 <code>TiEt4</code>나 <code>ZrMe4</code>처럼 열역학적으로 불안정한
              금속 알킬 Precursor도 조각 빈도만 보고 합성 가능(Pass)으로 오탐하는 한계가 있었습니다.
            </p>
            <p style="margin:0; font-size:0.84rem; color:#475569; line-height:1.65;">
              <strong>SAPIENS</strong>는 Track 1의 프로리간드 합성성(<code>ligand_sa &le; 4.0</code>) 및 화학·배위 게이트로 합성 가능성을 판정하고,
              uMLIP 기반 3D 물리 지표($\\mathrm{BDE}_{\\min}$, $\\%V_{\\mathrm{bur}}$, $\\Delta E_{\\mathrm{dimer}}$)는 3/4 합의
              <strong>Soft Risk Flag</strong>로 이원화하여 오차단 없이 공정 리스크를 정밀 진단합니다.
            </p>
          </div>
        </div>
      </section>

      <section class="card">
        <h3 style="margin:0 0 10px 0; font-size:1.12rem; font-weight:800; color:#0f172a;">
          3. SAPIENS v3 판정·플래그 분리 아키텍처
        </h3>
        <div style="background:#f8fafc; border:1px solid #cbd5e1; border-radius:8px; padding:12px 16px; margin-bottom:12px; font-size:0.9rem; overflow-x:auto;">
          $$\\mathrm{Pass}_{\\mathrm{SAPIENS}} = \\big(\\texttt{ligand\\_sa} \\le 4.0\\big) \\;\\wedge\\; \\big(\\mathrm{Gate}_{\\mathrm{chem/coord}} = \\mathrm{Pass}\\big), \\qquad \\mathrm{RiskFlags}_{\\mathrm{phys}} = \\mathbb{I}\\!\\big(N_{\\mathrm{agree}}^{\\mathrm{uMLIP}} \\ge 3/4\\big)$$
        </div>
        <div style="display:grid; grid-template-columns:repeat(auto-fit, minmax(260px, 1fr)); gap:12px; font-size:0.84rem; color:#334155; margin-bottom:14px;">
          <div style="border-left:3px solid #2563eb; padding-left:12px;">
            <strong style="color:#0f172a;">Track 1 — 프로리간드 합성성 및 화학·배위 게이트</strong>
            <p style="margin:4px 0 0 0; line-height:1.65;">
              프리커서는 금속/준금속 중심과 프로리간드($\\mathrm{HL}_i$)를 분리한 뒤 각 리간드의
              $\\min(\\text{BR-SAScore},\\, \\text{SAScore})$ 최댓값으로 평가하고, 단순 무기 리간드(<code>H, F, Cl, Br, I, O, S, CO</code>)를
              정규화합니다. <code>d10</code>(Zn/Cd/Hg)·<code>Cp</code>·상용 <code>Si2H6</code> 오탐을 교정한 화학·배위 게이트와 결합하여
              합성 불가 대조군 40/40을 100% 차단합니다.
            </p>
          </div>
          <div style="border-left:3px solid #0d9488; padding-left:12px;">
            <strong style="color:#0f172a;">Track 2 — uMLIP 3D 물리 Soft Risk Flag ($E_{\\mathrm{coh}}$ 제외)</strong>
            <p style="margin:4px 0 0 0; line-height:1.65;">
              ETKDGv3(실패 시 4d/5d 배위 템플릿 폴백) 및 <code>SevenNet-0</code> LBFGS 이완 구조 위에서
              최소 결합 해리 에너지($\\mathrm{BDE}_{\\min} &lt; 25\\,\\text{kcal/mol}$), 계층적 이합체화 에너지($\\Delta E_{\\mathrm{dimer}} &lt; -25\\,\\text{kcal/mol}$),
              입체 과밀($\\%V_{\\mathrm{bur}} &gt; 83.5\\%$)을 평가하되, uMLIP 앙상블 4개 모델 중 3개 이상 합의 시 기각 대신 경고 플래그를 부여합니다.
            </p>
          </div>
        </div>
        <div style="background:linear-gradient(135deg, #f0fdfa 0%, #eff6ff 100%); border:1px solid #99f6e4; border-radius:10px; padding:14px 16px;">
          <div style="font-size:0.86rem; font-weight:800; color:#0f766e; margin-bottom:6px;">
            uMLIP 로버스트 앙상블 및 불확실성 정량화 (UQ 확장)
          </div>
          <p style="margin:0 0 8px 0; font-size:0.83rem; color:#1e293b; line-height:1.65;">
            단일 포텐셜의 외삽 편차 및 발산 이상값(<code>|BDE| &gt; 300</code>, <code>|&Delta;E<sub>dimer</sub>| &gt; 250 kcal/mol</code>)을 제어하기 위해,
            단일 이완 구조($\\mathbf{R}^*$) 위에서 <strong>4종 이종 uMLIP</strong>(<code>SevenNet-0</code> · <code>MACE-OMol</code> · <code>MACE-MP-0</code> · <code>ORB-v3-omol</code>)의
            단일점 물리량을 교차 평가하는 로버스트 앙상블 지표(<code>compute_ensemble_sapis_metrics()</code>)를 적용합니다.
          </p>
          <div style="background:#ffffff; border:1px solid #cbd5e1; border-radius:8px; padding:10px 14px; margin-bottom:8px; font-size:0.86rem; overflow-x:auto;">
            $$\\widehat{\\mathrm{BDE}}_{\\min} = \\operatorname{median}_{m \\in \\mathcal{V}}\\!\\big(\\mathrm{BDE}_{\\min}^{(m)}\\big), \\qquad \\sigma_{\\mathrm{BDE}} = \\operatorname{std}_{m \\in \\mathcal{V}}\\!\\big(\\mathrm{BDE}_{\\min}^{(m)}\\big), \\qquad N_{\\mathrm{flag}} = \\sum_{m \\in \\mathcal{V}} \\mathbb{I}\\!\\big(\\mathrm{BDE}_{\\min}^{(m)} &lt; 25\\big)$$
          </div>
          <div style="display:flex; flex-wrap:wrap; gap:8px; font-size:0.78rem;">
            <span style="background:#dcfce7; color:#15803d; border:1px solid #86efac; padding:3px 9px; border-radius:999px; font-weight:700;">Confidence: High ($|\\mathcal{V}| \\ge 3$ &amp; $\\sigma_{\\mathrm{BDE}} \\le 5\\,\\text{kcal/mol}$)</span>
            <span style="background:#fef3c7; color:#b45309; border:1px solid #fde68a; padding:3px 9px; border-radius:999px; font-weight:700;">Confidence: Med ($5 &lt; \\sigma_{\\mathrm{BDE}} \\le 15\\,\\text{kcal/mol}$)</span>
            <span style="background:#fee2e2; color:#b91c1c; border:1px solid #fca5a5; padding:3px 9px; border-radius:999px; font-weight:700;">Confidence: Low ($\\sigma_{\\mathrm{BDE}} &gt; 15\\,\\text{kcal/mol}$ &middot; DFT 검증 권장)</span>
          </div>
        </div>
      </section>
    """
