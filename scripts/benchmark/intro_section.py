"""Introduction Tab Builder (``소개``) for SAPIENS.

Generates the standalone HTML content for the model introduction tab
(``#tab-content-intro``, button label ``소개``), documenting the official
model name ``SAPIENS``, its full name, Latin etymology, and v3 decoupled
3-axis architecture (synthesizability filter, chemistry/coordination rule
gate, uMLIP physical risk flags).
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
              <li><strong>합성 판정:</strong> 합성성 필터 $\\le 4.0$ &amp; 화학·배위 규칙 게이트</li>
              <li><strong>물리 진단:</strong> uMLIP 리스크 플래그 (판정 불변)</li>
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
              <strong>SAPIENS</strong>는 이 문제를 서로 독립적인 세 축으로 나눠 다룹니다. 프로리간드 합성성 필터(<code>ligand_sa &le; 4.0</code>)는
              실재 프리커서를 불가로 잘못 판정하는 오류를, 화학·배위 규칙 게이트는 불안정 화합물을 가능으로 잘못 판정하는 오류를 맡고,
              uMLIP 3D 물리 지표($\\mathrm{BDE}_{\\min}$, $\\%V_{\\mathrm{bur}}$, $\\Delta E_{\\mathrm{dimer}}$)는 판정을 바꾸지 않는 3/4 합의
              <strong>Soft Risk Flag</strong>로 공정 리스크만 표시합니다.
            </p>
          </div>
        </div>
      </section>

      <section class="card">
        <h3 style="margin:0 0 10px 0; font-size:1.12rem; font-weight:800; color:#0f172a;">
          3. SAPIENS v3 3축 필터 아키텍처
        </h3>
        <p style="margin:0 0 10px 0; font-size:0.86rem; color:#475569; line-height:1.65;">
          합성 가능/불가 이진 판정은 서로 독립적으로 계산되는 <strong>필터 ①</strong>과 <strong>필터 ②</strong>의 AND로 정해지고,
          <strong>필터 ③</strong>은 판정을 바꾸지 않는 물리 리스크 진단입니다. 세 축은 맡는 오류 유형이 다르므로 기여도 따로 측정합니다
          (검증 집합: 프리커서 227건 + 합성 불가 대조군 40건).
        </p>
        <div style="background:#f8fafc; border:1px solid #cbd5e1; border-radius:8px; padding:12px 16px; margin-bottom:12px; font-size:0.9rem; overflow-x:auto;">
          $$\\mathrm{Pass}_{\\mathrm{SAPIENS}} = \\underbrace{\\big(\\texttt{ligand\\_sa} \\le 4.0\\big)}_{\\text{필터 ①}} \\;\\wedge\\; \\underbrace{\\big(\\mathrm{Gate}_{\\mathrm{chem/coord}} = \\mathrm{Pass}\\big)}_{\\text{필터 ②}}, \\qquad \\underbrace{\\mathrm{RiskFlags}_{\\mathrm{phys}} = \\mathbb{I}\\!\\big(N_{\\mathrm{agree}}^{\\mathrm{uMLIP}} \\ge 3/4\\big)}_{\\text{필터 ③ (판정 불변)}}$$
        </div>
        <div style="display:grid; grid-template-columns:repeat(auto-fit, minmax(250px, 1fr)); gap:12px; font-size:0.84rem; color:#334155; margin-bottom:12px;">
          <div style="border-left:3px solid #2563eb; padding-left:12px;">
            <strong style="color:#0f172a;">필터 ① 프로리간드 합성성 — 참 판정 강화</strong>
            <p style="margin:4px 0 0 0; line-height:1.65;">
              금속/준금속 중심과 프로리간드($\\mathrm{HL}_i$)를 분리한 뒤 리간드별 $\\min(\\text{BR-SAScore},\\, \\text{SAScore})$의 최댓값으로 점수화하고,
              단순 무기 리간드(<code>H, F, Cl, Br, I, O, S, CO</code>)는 정규화합니다. 분자 전체를 유기 SA 모델에 넣으면 프리커서 45/227만 통과하지만,
              금속 분리 후 219/227이 통과합니다. 이 필터 단독으로는 대조군을 한 건도 막지 못합니다(0/40, 대조군 점수 1.0~3.3).
            </p>
          </div>
          <div style="border-left:3px solid #dc2626; padding-left:12px;">
            <strong style="color:#0f172a;">필터 ② 화학·배위 규칙 게이트 — 거짓 판정 억제</strong>
            <p style="margin:4px 0 0 0; line-height:1.65;">
              점수와 무관하게 SMARTS·토폴로지 규칙(카복실산, 비활성 알케인, 동종 전이금속 $sp^3$ 알킬, 다중 수산화물, 과밀 폴리아릴,
              변형 Si 고리, 사슬형·π-공액 주족 수소화물)으로 불안정·비현실 구조를 차단합니다. 단독으로 대조군 40/40을 차단하고 프리커서 오차단은 없습니다(0/227).
            </p>
          </div>
          <div style="border-left:3px solid #0d9488; padding-left:12px;">
            <strong style="color:#0f172a;">필터 ③ uMLIP 물리 리스크 플래그 — 판정 불변 진단</strong>
            <p style="margin:4px 0 0 0; line-height:1.65;">
              ETKDGv3(실패 시 4d/5d 배위 템플릿 폴백)·<code>SevenNet-Omni</code> 이완 구조 위에서 $\\mathrm{BDE}_{\\min} &lt; 25$, $\\Delta E_{\\mathrm{dimer}} &lt; -25\\,\\text{kcal/mol}$,
              $\\%V_{\\mathrm{bur}} &gt; 83.5\\%$를 uMLIP 앙상블 3개 모델 중 2개 이상 합의 시 경고로 표시합니다($E_{\\mathrm{coh}}$ 제외).
              프리커서 37/227, 대조군 6/40에 걸립니다. 저 BDE 15건 중 5건은 InMe<sub>3</sub>·THF, GaMe<sub>3</sub>·아민처럼 3개 모델 모두 공여체 해리에 6~19 kcal/mol을 주는 In/Ga 알킬 루이스 산·염기 부가물(실제로 약한 배위 결합), 4건은 PF<sub>3</sub> 착물(Ir/Rh(PF<sub>3</sub>)<sub>4</sub>H, Pt(PF<sub>3</sub>)<sub>4</sub>)과 In(triaz)<sub>3</sub>처럼 의도적으로 열 해리성 리간드를 쓴 사례이고, Ru 카보닐 2건(Ru(DMBD)(CO)<sub>3</sub>, Ru(CO)<sub>2</sub>(mhdk)<sub>2</sub>; 11~27 kcal/mol)과 In(thd)<sub>3</sub>(18~29 kcal/mol)는 두 모델만 25 kcal/mol 미만인 경계 사례이며, Ir(acac)<sub>3</sub>·Rh(acac)<sub>3</sub>(acac 라디칼 해리, SevenNet-Omni 13.9·7.6 kcal/mol; 열린 껍질 조각의 스핀을 모르는 MLIP 값)와 Ir(CO)<sub>3</sub>(tBu<sub>3</sub>Cyp)(모델 간 9.7~25.1 kcal/mol) 3건은 DFT 확인 대상입니다. 이합체 23건 중 22건은 할로겐·알콕사이드·아마이드·β-다이케토네이트로 가교할 수 있는 주족·알칼리(토)금속 프리커서와 Ta 할라이드(TaCl<sub>5</sub>, TaF<sub>5</sub>)이고 AlCl<sub>3</sub>·DMAH·알칼리 <i>tert</i>-부톡사이드처럼 회합한 채로 기화되는 프리커서를 포함하므로 비휘발성이 아니라 회합 경향을 뜻하고, 전이금속 착물 1건(Rh(acac)<sub>3</sub>)은 DFT 확인 대상입니다. 대조군 6건은 수산화물 4건과 실라사이클로뷰타다이엔·CoEt<sub>4</sub>(저 BDE)입니다.
              따라서 판별기가 아니라 열 예산·공정 창을 점검할 대상을 표시하는 장치입니다.
            </p>
          </div>
        </div>
        <div style="overflow-x:auto; margin-bottom:8px;">
          <table style="width:100%; border-collapse:collapse; font-size:0.82rem; color:#1e293b;">
            <thead>
              <tr style="background:#f1f5f9;">
                <th style="text-align:left; padding:6px 8px; border-bottom:1px solid #cbd5e1;">축</th>
                <th style="text-align:left; padding:6px 8px; border-bottom:1px solid #cbd5e1;">맡는 오류</th>
                <th style="text-align:right; padding:6px 8px; border-bottom:1px solid #cbd5e1;">프리커서 통과 (/227)</th>
                <th style="text-align:right; padding:6px 8px; border-bottom:1px solid #cbd5e1;">대조군 차단 (/40)</th>
                <th style="text-align:left; padding:6px 8px; border-bottom:1px solid #cbd5e1;">판정 영향</th>
              </tr>
            </thead>
            <tbody>
              <tr><td style="padding:5px 8px;">필터 ① 단독</td><td style="padding:5px 8px;">위음성(실재 물질 기각)</td><td style="padding:5px 8px; text-align:right;">219</td><td style="padding:5px 8px; text-align:right;">0</td><td style="padding:5px 8px;">결정</td></tr>
              <tr style="background:#f8fafc;"><td style="padding:5px 8px;">필터 ② 단독</td><td style="padding:5px 8px;">위양성(불안정 물질 통과)</td><td style="padding:5px 8px; text-align:right;">227</td><td style="padding:5px 8px; text-align:right;">40</td><td style="padding:5px 8px;">결정</td></tr>
              <tr><td style="padding:5px 8px;"><strong>① ∧ ②</strong></td><td style="padding:5px 8px;">이진 판정</td><td style="padding:5px 8px; text-align:right;"><strong>219</strong></td><td style="padding:5px 8px; text-align:right;"><strong>40</strong></td><td style="padding:5px 8px;">최종 Pass/Fail</td></tr>
              <tr style="background:#f8fafc;"><td style="padding:5px 8px;">필터 ③</td><td style="padding:5px 8px;">공정 리스크 누락</td><td style="padding:5px 8px; text-align:right;">플래그 33</td><td style="padding:5px 8px; text-align:right;">플래그 5</td><td style="padding:5px 8px;">없음 (경고만)</td></tr>
            </tbody>
          </table>
        </div>
        <p style="margin:0 0 14px 0; font-size:0.78rem; color:#64748b; line-height:1.6;">
          ※ 필터 ②의 40/40은 규칙을 이 대조군을 보며 설계한 표본 내 결과이므로 일반화 성능의 근거로 쓰기 어렵습니다.
          또한 동종 $sp^3$ 알킬 규칙은 d-블록에만 적용되고 β-H를 보지 않아, <code>Ti(CH2tBu)4</code> 같은 β-H 부재 알킬은 차단되고 주족 알킬(<code>TMIn</code>, <code>TMA</code>)은 평가 대상에서 빠집니다.
        </p>
        <div style="background:linear-gradient(135deg, #f0fdfa 0%, #eff6ff 100%); border:1px solid #99f6e4; border-radius:10px; padding:14px 16px;">
          <div style="font-size:0.86rem; font-weight:800; color:#0f766e; margin-bottom:6px;">
            uMLIP 로버스트 앙상블 및 불확실성 정량화 (UQ 확장)
          </div>
          <p style="margin:0 0 8px 0; font-size:0.83rem; color:#1e293b; line-height:1.65;">
            단일 포텐셜의 외삽 편차 및 발산 이상값(<code>|BDE| &gt; 300</code>, <code>|&Delta;E<sub>dimer</sub>| &gt; 250 kcal/mol</code>)을 제어하기 위해,
            단일 이완 구조($\\mathbf{R}^*$) 위에서 <strong>3종 이종 uMLIP</strong>(<code>SevenNet-Omni</code> · <code>MACE-OMol</code> · <code>ORB-v3-omol</code>)의
            단일점 물리량을 교차 평가하는 로버스트 앙상블 지표(<code>compute_ensemble_sapis_metrics()</code>)를 적용합니다.
            <code>MACE-MP-0</code>은 쓰지 않습니다. 결정 데이터(MPtrj)로 학습한 이 모델은 같은 구조에서 다른 세 모델과 15 kcal/mol 넘게 다른 경우가 293건 중 139~205건이었고, <code>MACE-OMol</code>과 <code>ORB-v3-omol</code>은 서로 10건이었습니다.
          </p>
          <div style="background:#ffffff; border:1px solid #cbd5e1; border-radius:8px; padding:10px 14px; margin-bottom:8px; font-size:0.86rem; overflow-x:auto;">
            $$\\widehat{\\mathrm{BDE}}_{\\min} = \\operatorname{median}_{m \\in \\mathcal{V}}\\!\\big(\\mathrm{BDE}_{\\min}^{(m)}\\big), \\qquad \\sigma_{\\mathrm{BDE}} = \\operatorname{std}_{m \\in \\mathcal{V}}\\!\\big(\\mathrm{BDE}_{\\min}^{(m)}\\big), \\qquad N_{\\mathrm{flag}} = \\sum_{m \\in \\mathcal{V}} \\mathbb{I}\\!\\big(\\mathrm{BDE}_{\\min}^{(m)} &lt; 25\\big)$$
          </div>
          <div style="display:flex; flex-wrap:wrap; gap:8px; font-size:0.78rem;">
            <span style="background:#dcfce7; color:#15803d; border:1px solid #86efac; padding:3px 9px; border-radius:999px; font-weight:700;">Confidence: High ($\\sigma_{\\mathrm{BDE}} \\le 5\\,\\text{kcal/mol}$)</span>
            <span style="background:#fef3c7; color:#b45309; border:1px solid #fde68a; padding:3px 9px; border-radius:999px; font-weight:700;">Confidence: Med ($5 &lt; \\sigma_{\\mathrm{BDE}} \\le 15\\,\\text{kcal/mol}$)</span>
            <span style="background:#fee2e2; color:#b91c1c; border:1px solid #fca5a5; padding:3px 9px; border-radius:999px; font-weight:700;">Confidence: Low ($\\sigma_{\\mathrm{BDE}} &gt; 15\\,\\text{kcal/mol}$ &middot; DFT 검증 권장)</span>
          </div>
        </div>
      </section>
    """
