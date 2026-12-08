# REPO_AUDIT — one-form-spectral-structure

**Data:** 2026-12-07, atualizada em 2026-12-08 · **Revisão de:** `origin/main` = `1595231` (merge do PR #1) · **Visibilidade do repositório:** público

Este diagnóstico atende ao pedido de atualização do repositório com rigor de submissão. Ele cobre a varredura de segredos, o inventário, o rigor físico e numérico, os riscos e o plano. A §5 registra o que foi executado.

**Edição pública.** Os detalhes da máquina local e do trabalho de pesquisa ainda não publicado foram resumidos. Nenhuma conclusão sobre o conteúdo deste repositório foi omitida.

---

## 0. Método

| Ferramenta | Versão | Alvo | Comando |
|---|---|---|---|
| gitleaks | 8.30.1 | histórico completo (`--all`) | `gitleaks git . --redact --log-opts=--all` |
| gitleaks | 8.30.1 | cópia de trabalho, incluindo não rastreados | `gitleaks dir . --redact --max-target-megabytes 50` |
| trufflehog | 3.100.1 | histórico git | `trufflehog git file://. --results=verified,unverified,unknown` |
| trufflehog | 3.100.1 | sistema de arquivos | `trufflehog filesystem .` |
| git-secrets | awslabs HEAD | histórico e árvore rastreada | `git secrets --scan-history` / `--scan` |
| detect-secrets | 1.5.0 | arquivos rastreados | `detect-secrets scan` |
| ruff | 0.15.4 | arquivos `.py` rastreados | `ruff check --statistics` |
| pytest + pytest-cov | 8.4.1 / 7.0.0 | `tests/` | ver §1.4 |

Os padrões do git-secrets foram passados por `git -c secrets.patterns=…`, sem gravar nada em `.git/config`. Cobrem chaves de provedores de nuvem, tokens do GitHub, OpenAI, Hugging Face e Google e chaves privadas PEM.

Um controle positivo, com uma chave falsa num repositório temporário, **disparou** como esperado. Sem esse controle, um resultado vazio não provaria nada.

---

## 1. Inventário

### 1.1 Repositório e Git

- **Remoto:** GitHub, público. Branch padrão `main`. O PR #1 (`thesis/v0.5.8`) foi incorporado em 2026-10-29 por *merge commit*.
- **Tamanho:** `.git` ocupa 77 MB. O maior blob do histórico é `data/literature.db`, com 14,5 MB. Fica abaixo dos limites do GitHub, e Git LFS **não é necessário**.
- **Autoria dos commits:** dois endereços de e-mail, ambos já públicos nos metadados do histórico.

### 1.2 Linguagens e conteúdo rastreado (569 arquivos)

| Tipo | Arquivos | Observação |
|---|---|---|
| JSON/XML/CSV | 287 / 89 / 15 | 369 deles ficam em `data/`, a maioria caches de APIs bibliográficas (`data/api_responses/`) |
| Python | 71 (~16,5 mil linhas) | `reproducibility/` reúne física e numérica, `scripts/` bibliografia e auditoria, `tests/` os testes |
| Markdown | 70 | notas de derivação (`notes/`), relatórios e livros de registro |
| LaTeX | 6 `.tex` + `.bib` | `paper/paper.tex` (v0.5.8) e o resumo de discussão |

### 1.3 Dependências

- `requirements.txt` contém apenas versões mínimas.
- `constraints.txt` fixa **pins exatos**, verificados em *clean-room* no Windows e no Ubuntu 24.04. A CI instala com `-c constraints.txt`.
- `reproducibility/requirements-certified.txt` fixa `python-flint==0.9.0`, o backend Arb. `requirements-pdf.txt` exige PyMuPDF.
- Não havia `pyproject.toml`. Na prática, o `constraints.txt` faz o papel de *lock file*.
- **pip-audit** sobre `constraints.txt`: nenhuma vulnerabilidade conhecida em 2026-12-08.
- **Ambiente local da auditoria:** estava fora dos pins (numpy 2.3.5, scipy 1.15.3 e sympy 1.13.1, contra 2.5.4, 1.18.1 e 1.14.0). As execuções numéricas posteriores a esta auditoria usam um ambiente virtual instalado com `-c constraints.txt`.

### 1.4 Testes e cobertura

| Medição | Testes | Resultado | Cobertura (`reproducibility/` + `scripts/`) |
|---|---|---|---|
| Local, worktree limpo de `origin/main`, com python-flint e fora dos pins | 570 | 569 aprovados, 1 pulado (`test_paper_compiles_cleanly`, que exige LaTeX) | 59 % (4275 instruções) |
| **CI, job `tests`** (PR #3, sem python-flint) | 515 | 512 aprovados, 3 pulados | **47 %** |

- **Leitura correta da cobertura.** Alguns scripts têm cobertura baixa ou nula no pytest porque a CI os executa via `make.py numerics` e compara as saídas byte a byte: `analysis.py`, `extended_analysis.py`, `falsification_suite.py` e `figure_data.py`. A cobertura pelo pytest subestima, portanto, a verificação real.
- **Onde a cobertura é alta.** Os módulos de física central ficam entre 91 % e 98 %:
  - `three_photon_*`;
  - `nonlinear_probe_eh`;
  - `transport_linear_probe`;
  - `one_loop_certified`;
  - `verify_one_loop_output`;
  - `moment_conditions`.
- **Onde estão os buracos reais.** Em `scripts/scilit/`, que é ferramenta de bibliografia e não física: `harvest`, `export`, `queries`, `claims` e `library` têm 0 %, e `sources` tem 25 %.
- **Limiar.** É de 45 %, os 47 % medidos na CI menos 2 pontos (PR #3). Deve subir à medida que entram testes, e nunca baixar para fazer uma mudança passar.
- **Antes desta auditoria,** nenhum teste usava `hypothesis`. Ver §3.

### 1.5 Lint, formatação e tipagem

Não existia configuração de ruff, black, isort, mypy nem pre-commit.

**`ruff check` com as regras padrão (E4, E7, E9, F): 115 ocorrências.**

| Regra | Ocorrências |
|---|---|
| E731, *lambda-assignment* | 64 |
| E702, vários comandos na mesma linha | 23 |
| E402, import fora do topo | 12 |
| E741 | 7 |
| F401, import não usado | 5 |
| F841 | 2 |

Não há `except:` nu (E722). Há um único `except Exception`, em `scripts/literature_harvester.py:157`.

**Regras ampliadas.**

| Regra | Ocorrências | Avaliação |
|---|---|---|
| ANN001 / ANN201, tipos ausentes | 1230 / 665 | tipagem esparsa |
| D103, função pública sem docstring | 327 | — |
| T201, `print` | 140 | quase todos são a saída intencional de scripts de reprodução |
| B023, closure sobre variável de laço | 24 | **não são bugs**: nos sítios inspecionados, o lambda é consumido por `quad` na mesma iteração |
| S608, SQL montado com strings | 7 | **falso positivo**: os nomes de coluna vêm de lista branca e os valores usam `?` |

**mypy**, no modo padrão, sobre `reproducibility/` e `scripts/`: 2 avisos de inferência, nenhum defeito.

**Restrição importante: não reformatar o repositório inteiro.** O README é lido por `tests/test_claim_graph.py`, que extrai a seção `## Claim ledger … ## Status`. Além disso, vários scripts e testes fixam SHA-256 de fontes e registros:

- `scripts/archive_certificate_sources.py`
- `tests/test_pdf_qa_record.py`
- `tests/test_scilit_integrity.py`
- `tests/test_one_loop_verifier.py`

`study/releases/**` está marcado como `-text` no `.gitattributes`. Um `black .` ou `ruff --fix` global invalidaria registros de proveniência e guardas byte a byte da CI.

### 1.6 CI existente

Havia um único arquivo, `.github/workflows/tests.yml`, com três jobs.

| Job | O que faz |
|---|---|
| `tests` | Suíte completa e guarda byte a byte das saídas numéricas determinísticas. Também compara cientificamente quatro arquivos dependentes de plataforma, reconstrói os livros de auditoria e reproduz a bibliografia offline. Proíbe artefatos gerados no índice. |
| `certified` | Arb via python-flint; *skip* conta como falha; reintegração independente |
| `paper` | validação estrutural do LaTeX; compilação limpa (qualquer *warning* falha); artefatos em PDF |

**Pontos fortes:**

- as actions estão fixadas por SHA de commit;
- o runner é `ubuntu-24.04`;
- `permissions: contents: read`;
- `persist-credentials: false`.

**O que faltava:**

- workflow de segurança (gitleaks, CodeQL, pip-audit);
- `dependabot.yml`;
- job de lint e limiar de cobertura.

### 1.7 Notebooks

Nenhum `.ipynb` está rastreado. `study/`, a pasta do caderno pedagógico, está ignorada por decisão registrada em 2026-10-24.

### 1.8 Documentação

**Existia:**

- `README.md`, cuja seção *Claim ledger* é verificada por teste;
- `CITATION.cff` (v0.5.8, MIT) e `LICENSE` (MIT);
- `CHANGELOG_PAPER.md`, `DECISIONS.md`, `FINAL_REPORT.md`, `ROADMAP_CIENTIFICO.md` e `RED_TEAM_REPORT.md`;
- as notas de derivação `notes/E2c_*`, `E3_*` e `E4_*` e as provas de H3.

**Faltava:**

- `docs/PHYSICS.md` e `docs/ARCHITECTURE.md`;
- `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md` e `SECURITY.md`;
- um `CHANGELOG.md` no formato Keep a Changelog;
- `.env.example` e `pyproject.toml`.

### 1.9 Layout

| Pasta | Conteúdo |
|---|---|
| `reproducibility/` | física e numérica |
| `scripts/` | bibliografia, auditoria e build |
| `tests/` | testes |
| `paper/` | manuscrito |
| `notes/` | derivações |
| `data/` | dados bibliográficos versionados |
| `output/data/` | saídas numéricas versionadas e guardadas pela CI |
| `.agent/` | evidências e o grafo de afirmações |

A reorganização para `src/` foi **considerada e não recomendada agora**. Ela quebraria:

- os caminhos fixados em registros SHA-256;
- as edições congeladas em `study/releases`;
- os `git diff --exit-code` da CI sobre `output/data` e `paper/figures`;
- as citações de caminho nas notas e no paper.

Se for feita, deve ir para a v0.6, com migração explícita dos registros.

### 1.10 Cópia de trabalho local

**Pesquisa em andamento.** Trabalho de pesquisa de dezembro de 2026 está numa branch local, com cópia de segurança fora da pasta sincronizada. Fica fora deste repositório até decisão do autor.

**Itens que nunca devem ser publicados.** A cópia de trabalho também contém cópias de segurança da árvore e cópias locais de publicações de terceiros. Contém ainda manifestos de recuperação de disco, áreas de trabalho de agentes e rascunhos de correspondência. Desde o PR #2, o `.gitignore` cobre todos eles, e `git ls-files -ci --exclude-standard` continua vazio, ou seja, nenhum arquivo rastreado passou a ser ignorado.

---

## 2. Varredura de segredos: resultado

| Ferramenta e alvo | Achados brutos | Reais | Natureza dos falsos positivos |
|---|---|---|---|
| gitleaks, histórico | 360 | **0** | chaves de citação (`"key": "luscher_wolff_1990"`), chaves de referência do Crossref (`PhysRevD.20.3239Cc1R1`), digest SHA-256 público de release |
| gitleaks, cópia de trabalho | 2646 | **0** | as mesmas, mais manifestos SHA-256 locais e fixtures de pacotes em ambientes virtuais ignorados |
| trufflehog, git | 0 | **0** | — |
| trufflehog, sistema de arquivos | 199 não verificados, 0 verificados | **0** | manifestos SHA-256, bancos de pacotes TeX, exemplos do urllib3, um UUID de autor do INSPIRE |
| git-secrets, histórico e árvore | 0 (controle positivo OK) | **0** | — |
| detect-secrets, rastreados | **131** | **0** | SHA-256 de proveniência; `next_cursor` de paginação do OpenAlex; o bloco fonético de autor `"signature_block":"APANASAFACHl"` do INSPIRE, que casa com o padrão de credencial Artifactory |

**O 131º achado e a armadilha do Windows.** A primeira linha de base, gerada no Windows, tinha 130 achados. O job do PR #2 no Linux encontrou um a mais.

- **Causa:** no Windows, o Python lê arquivos na página de código ANSI, e o detect-secrets **pula em silêncio** todo arquivo que não é ASCII puro.
- **Confirmação:** uma nova varredura completa com `PYTHONUTF8=1` acrescentou exatamente esse achado, que foi auditado.
- **Registro:** `SECURITY.md` orienta a usar `PYTHONUTF8=1` no Windows.

**Tráfego externo da varredura.** O `trufflehog filesystem` roda por padrão com verificação ativa. Ele enviou os 199 candidatos (hashes, UUIDs e exemplos de URL) às APIs dos respectivos provedores para testá-los. O impacto é desprezível, porque nenhum era segredo. Mesmo assim, o `security.yml` não usa trufflehog: usa gitleaks, que não faz chamadas externas.

**Nomes de arquivo sensíveis.** Não há `.env`, `.pem`, `.key`, `.p12`, `.pfx`, `id_rsa`, `credentials*` ou `secrets.yaml` rastreados, nem no histórico.

**Dados pessoais (PII, não segredos).**

| Ocorrência | Onde | Natureza e destino |
|---|---|---|
| E-mail do autor | `paper/paper.tex` | Contato de autor no manuscrito, intencional. Mantido. |
| E-mail do autor | constante `_KEY_CONTACT` em `scripts/scilit/sources.py` | Faz parte das chaves SHA-256 do cache offline das APIs e **nunca é enviado**. As requisições usam só `SCILIT_CONTACT`, vazia por padrão. Removê-la quebraria `make.py bib`. Mantida. |
| E-mail do autor | 3 respostas de API em cache (`data/api_responses/openalex_*.json`) | Entrada da reprodução offline, verificada byte a byte pela CI. Mantido. |
| Caminho absoluto local | `HANDOFF_CLAUDE.md`, linhas 10 e 123 | Substituído linha por linha no PR #2. |
| Identificador de sessão de agente | `HANDOFF_CLAUDE.md:123` | Não é credencial. Removido no PR #2. |
| Caminho absoluto local | `data/retrieval_provenance.json` | É registro de proveniência de uma execução passada e fica como está. A origem foi corrigida no PR #3: `scripts/scilit/export.py` passou a gravar o caminho relativo ao repositório. |

**Reescrita de histórico.** Não é necessária, porque **nenhum segredo foi encontrado**. O e-mail já é público nos metadados dos commits, e reescrever não o retiraria dos clones e forks existentes.

---

## 3. Rigor físico e matemático por módulo

**Convenções globais.** Unidades naturais, \(\hbar=c=1\), com a massa do férmion \(m=1\) nos benchmarks. As grandezas são adimensionais por construção: \(u=mr\), \([\Phi]=m^2\) e \([D]=m^3\). Ver `docs/PHYSICS.md`.

**Itens genéricos de checklist que não se aplicam:**

- CFL, von Neumann e conservação de energia de integradores temporais: **não há** solver de evolução temporal nem malha de EDP;
- *seeds* de frameworks de ML e checkpoints: **não há** ML.

**Os análogos corretos aqui:**

- identidades de Ward;
- positividade e monotonicidade completa de transformadas de Laplace de medidas positivas;
- regras de soma;
- limites conhecidos (Euler–Heisenberg em baixa energia, assintóticas de Uehling e Wichmann–Kroll);
- invariância de calibre;
- certificação intervalar (Arb).

| Módulo | Formulação documentada em | Verificação existente | Lacunas |
|---|---|---|---|
| `analysis.py` | docstring (Källén–Lehmann, Dirac de um loop) e `paper/` | 5 arquivos de teste; `SEED` fixo em `default_rng` | — |
| `one_loop_certified.py`, `run_one_loop_certificates.py`, `verify_one_loop_output.py` | docstrings (Arb, cauda analítica, entradas racionais exatas) | job `certified` na CI; reintegração independente | — |
| `interval_bounds.py`, `moment_conditions.py`, `spectral_weight_certificates.py` | docstrings (certificados duais exatos, intervalos) | 3, 2 e 1 arquivos de teste; propriedades no PR #4 | tipagem esparsa |
| `falsification_suite.py`, `spectral_models.py` | docstrings (modelos adversariais, medidas com sinal) | 3 e 4 arquivos de teste; propriedades no PR #4 | ver o achado abaixo |
| `laplace_geometry.py` | `manuscript/apendice_geometria_laplace.qmd` | 2 arquivos de teste | — |
| `rpa_kernel_conditions.py` | `notes/H3_RPA_proof_note_2026-09-29.md` | `test_rpa_*`, `test_h3_*` | — |
| `transport_linear_probe.py` (E2c) | `notes/E2c_transport_linear_probe.md` | `test_e2c_transport.py`, incluindo as taxas medidas | só 1 arquivo de teste |
| `nonlinear_probe_eh.py` (E3) | `notes/E3_nonlinear_probe_EH.md` | `test_e3_nonlinear_probe.py`; `default_rng(0)` | tipagem ausente |
| `three_photon_amplitude.py`, `three_photon_window.py` (E4) | `notes/E4_three_photon_window.md` | Ward, expansão *on-shell*, séries da densidade, envoltória | — |

**Testes de propriedade (PR #4).** O Hypothesis escolhe medidas, massas e raios. Ele roda com `derandomize=True` e sem banco de exemplos, de modo que todas as máquinas sorteiam os mesmos exemplos.

| Propriedade | Teste |
|---|---|
| **Correção do *gate* de momentos** | Nunca declara incompatível uma medida positiva em \([0,\infty)\). |
| **Completude nas violações clássicas** | Detecta Cauchy–Schwarz (G2), massa abaixo de zero com momentos não negativos (G3) e momento não positivo (G1). |
| **Inversão do log-ratio** | `mass_from_log_ratio` inverte \(e^{-hM}\) e recusa razões fora de \((0,1]\). |
| **\(\Gamma\) como média do suporte** | \(\min\operatorname{supp}\le\Gamma(r)\le\max\operatorname{supp}\), \(\Gamma\) não cresce com \(r\) e \(\Phi\) é log-convexa. |
| **Covariância de escala** | \(\Phi(r;m)=m^2\Phi(mr;1)\) e \(\Gamma(r;m)=m\,\Gamma(mr;1)\), para um férmion de Dirac e um escalar complexo. |
| **Limite analítico** | \(\Gamma=e+p/(r+d)\) para uma densidade do tipo gama. |
| **Ordem de convergência observada** | Na lei de borda \(r(\Gamma-2m)\to p\), a ordem é 1. O valor observado sobe monotonamente de 0,94 a 0,99. |

**Sensibilidade dos testes.** Três mutantes do código sob teste foram detectados:

- o G3 deixa de ser reportado;
- a guarda de arredondamento é removida;
- \(\Gamma\) passa a ser calculado como \(a_2/a_1\).

**Achado.** Para expoente de borda \(p<1\), `power_density` calcula \((x-e)^{p-1}\) a partir de \(x-e\). Perto de uma borda não nula essa diferença cancela, e só cerca de 20 dos 30 dígitos de trabalho sobrevivem. Nenhum modelo do zoo usa \(p<1\) (os expoentes são 1, 3/2 e 5/2), então nenhum número publicado é afetado. O teste cobre \(p\ge1\) e registra o limite.

---

## 4. Riscos

| ID | Risco | Classe | Severidade | Estado em 2026-12-08 |
|---|---|---|---|---|
| R1 | Pesquisa recente só numa cópia local, depois de falha de disco | preservação | P0 | **Mitigado:** commits locais e cópia de segurança fora da pasta sincronizada |
| R2 | `.gitignore` não cobria cópias de segurança, publicações de terceiros, `.env*`, chaves nem `.venv`; um `git add -A` publicaria esse material | segurança / legal | P0 | **PR #2** |
| R3 | Faltava CI de segurança (gitleaks, CodeQL, pip-audit, dependabot) | segurança | P0/P1 | **PR #2** |
| R4 | Sem lint na CI, tipagem esparsa, sem `pyproject.toml` | qualidade | P2 | **PR #3** |
| R5 | Sem limiar de cobertura nem testes *property-based* | qualidade / corretude | P2 | **PRs #3 e #4** |
| R6 | Faltava documentação de governança | DX | P3 | **PR #5** |

---

## 5. Execução

Princípio: cada PR parte de um **worktree separado**, criado a partir de `origin/main`. Assim, nada do trabalho local não publicado vaza para PRs de higiene.

| PR | Branch | Conteúdo |
|---|---|---|
| #2 | `chore/security-hardening` | `.gitignore`, `.gitleaks.toml`, `.secrets.baseline` (131 achados auditados), `security.yml` (gitleaks, detect-secrets, pip-audit, CodeQL), `dependabot.yml`, `SECURITY.md`, `.env.example`, saneamento de `HANDOFF_CLAUDE.md` |
| #3 | `chore/tooling` | `pyproject.toml` (metadados, ruff, mypy, coverage), `requirements-dev.txt`, job `lint`, cobertura com limiar de 45 %, alvos `install`/`lint`/`typecheck`/`format`; correção do caminho absoluto em `export.py` |
| #4 | `test/physics-properties` | testes de propriedade (§3), `hypothesis` fixado |
| #5 | `docs/governance` | este documento, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `CHANGELOG.md`, `docs/PHYSICS.md`, `docs/ARCHITECTURE.md`, edições aditivas no README |

**Ordem de merge recomendada:** #2, #3, #4, #5. O #5 descreve as ferramentas dos três anteriores.

**Adiados por decisão:** `docs.yml` (site com deploy em gh-pages) e `release.yml`.

**Não recomendados agora:**

- reorganizar para `src/` (§1.9);
- `black` ou `ruff --fix` no repositório inteiro (§1.5);
- Git LFS (§1.1);
- reescrever o histórico (§2).

---

## 6. Hipóteses e decisões

**Hipóteses.**

- **H-a.** A licença MIT e o `CITATION.cff` existentes refletem a escolha do autor.
- **H-b.** O e-mail no `paper.tex` é contato público intencional.
- **H-c.** Os PRs têm destino `main`, com merge por squash.

**Decisões do mantenedor (2026-12-08):**

1. Manter o e-mail no `paper.tex`. A constante de `sources.py` fica: é chave de cache e nunca é enviada.
2. Sanear os caminhos locais em `HANDOFF_CLAUDE.md`, linha por linha, para que intervalos de linha citados continuem válidos.
3. A pesquisa de dezembro fica local até a publicação.
4. Os PRs são abertos por agente, e o squash-merge fica com o mantenedor.
5. `docs.yml` e `release.yml` ficam adiados.
6. O README recebe apenas edições aditivas. A contagem "570 tests" ficou desatualizada e deve ser revista pelo autor.
7. Um worktree local órfão, idêntico ao commit `0becf85` do histórico, será removido localmente pelo mantenedor.
