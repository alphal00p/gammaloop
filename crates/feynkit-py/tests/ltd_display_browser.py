"""Exercise exported installed_ltd_display.py output with Playwright.

Usage: python ltd_display_browser.py DIR [browser-executable] [chromium|webkit]
"""

import html
import json
import sys
from pathlib import Path

from generalized_energy_display_browser import (
    compact_runtime,
    mount_widget_csp,
    offline_fonts,
)
from playwright.sync_api import sync_playwright


def assert_math_labels(root):
    root.evaluate("""async root => {
      await document.fonts.ready;
      await new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
      const svg=root.querySelector('.lp-graph');
      const sources=root.querySelector('[data-drawing]').content.querySelector('[data-ltd-labels]');
      for(const label of svg.querySelectorAll('.lp-math-label')) {
        const pages=label.querySelectorAll(':scope > foreignObject');
        if(pages.length!==1||label.querySelector('use'))throw Error('missing direct local MathML label');
        const page=pages[0],content=page.firstElementChild,math=content?.querySelector('math');
        const source=[...sources.querySelectorAll('[data-label-key]')].find(source=>source.dataset.labelKey===label.dataset.labelKey);
        const expected=source?.querySelector('math');
        if(!svg.contains(page)||!math||math.namespaceURI!=='http://www.w3.org/1998/Math/MathML'
          ||!expected||!math.isEqualNode(expected))throw Error(`wrong MathML fragment for ${label.dataset.labelKey}`);
        if(math.querySelector('merror'))throw Error('invalid MathML label');
        const bounds=content.getBoundingClientRect(),matrix=page.getScreenCTM();
        const width=page.width.baseVal.value,height=page.height.baseVal.value;
        if(!matrix||![width,height,bounds.width,bounds.height].every(value=>Number.isFinite(value)&&value>0))
          throw Error('empty MathML label');
        if(Math.abs(width*Math.hypot(matrix.a,matrix.b)-bounds.width)>.5
          ||Math.abs(height*Math.hypot(matrix.c,matrix.d)-bounds.height)>.5)
          throw Error('MathML label bounds do not match the visible measurement');
        if(Math.abs(page.x.baseVal.value+width/2)>1e-6||Math.abs(page.y.baseVal.value+height/2)>1e-6)
          throw Error('MathML label is not centered on its native anchor');
        if(label.hasAttribute('data-edge-label')) {
          const hit=label.querySelector(':scope > rect');
          if(!hit||hit.getAttribute('fill')!=='transparent'
            ||['x','y','width','height'].some((name,i)=>+hit.getAttribute(name)!==[-8,-7,16,14][i]))
            throw Error('MathML replacement changed the fixed edge-label hit target');
        }
      }
    }""")


def main(directory, executable=None, engine="chromium"):
    sources = sorted(directory.glob("ltd-*.html"))
    assert sources, "Run installed_ltd_display.py first"
    with sync_playwright() as p:
        browser = getattr(p, engine).launch(
            executable_path=executable,
            args=["--no-sandbox"] if engine == "chromium" else [],
        )
        page = browser.new_page(
            viewport={"width": 800, "height": 1100}, device_scale_factor=1.5
        )
        offline_fonts(page)
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        for source in sources:
            page.set_content(source.read_text(encoding="utf-8"))
            root = page.locator(".feynkit-ltd-result").first
            assert root.get_attribute("data-ready") == "true"
            assert root.locator("details").count() == 2
            assert root.locator("details").evaluate_all(
                "nodes => nodes.every(e => !e.open)"
            )
            assert root.locator(".lp-graph").count() == 0
            assert root.locator(".lp-equation").is_visible()
            root.locator("[data-residue-graph] > summary").click()
            root.locator(".lp-graph").wait_for(state="visible")
            assert root.locator(".lp-path").count() or source.stem == "ltd-contact"
            root.evaluate(r"""root => {
              const svg=root.querySelector('.lp-graph');
              const native=root.querySelector('[data-drawing]').content;
              const arrows=[...native.querySelectorAll('[data-linnet-momentum]')];
              if(svg.querySelectorAll('[data-momentum-edge]').length!==arrows.length)throw Error('missing momentum arrows');
              for(const original of arrows) {
                const edge=JSON.parse(original.dataset.linnetDetail).edge;
                const rendered=svg.querySelector(`[data-momentum-edge="${edge}"]`);
                const paths=group=>JSON.stringify([...group.querySelectorAll('path')].map(p=>p.getAttribute('d')));
                if(paths(original)!==paths(rendered))throw Error('momentum geometry differs from Linnet');
                if(rendered.querySelectorAll('path').length!==2)throw Error('missing parallel curve or chevron');
              }
              // Every label has a native anchor, whatever the diagram style.
              for(const label of svg.querySelectorAll('.lp-math-label'))
                if(!/^translate\([-\d.e]+ [-\d.e]+\)/.test(label.getAttribute('transform')||''))
                  throw Error(`label ${label.dataset.labelKey} has no valid anchor`);
              for(const original of native.querySelectorAll('a[data-linnet-kind="edge"][transform]')) {
                const detail=JSON.parse(original.dataset.linnetDetail);
                if('half-edge' in detail)continue;
                const label=[...svg.querySelectorAll('.lp-math-label')].find(label=>
                  ['q','p'].some(symbol=>label.dataset.labelKey===`${symbol}-${detail.edge}`
                    ||label.dataset.labelKey.startsWith(`${symbol}-${detail.edge}-`)));
                if(!label.getAttribute('transform').startsWith(original.getAttribute('transform')))
                  throw Error('label moved from its native placement onto an edge hit target');
              }
            }""")
            assert_math_labels(root)
            # Reconstruct every displayed product, including common factors on
            # ancestors. Raised poles exercise signed sums and repeated energies.
            root.evaluate("""root => {
              const g=JSON.parse(root.querySelector('[data-ltd]').textContent);
              for(const r of g.residues) {
                const input=root.querySelector('[data-sum-input]');
                input.value=r.id;
                input.dispatchEvent(new KeyboardEvent('keydown',{key:'Enter',bubbles:true}));
                const expected=r.terms.flatMap(t=>t.chains.map(chain=>({
                  coefficient:t.coefficient,
                  factors:[...t.energies.map(i=>`energy-${i}`),...chain.map(i=>`surface-${i}`)].sort(),
                })));
                const actual=[...root.querySelectorAll('[data-ltd-term]')].map(leaf=>{
                  const factors=[...leaf.querySelectorAll('[data-factor-id]')].flatMap(e=>Array(Number(e.dataset.factorPower || 1)).fill(e.dataset.factorId));
                  for(let node=leaf.parentElement;node&&!node.matches('.lp-equation');node=node.parentElement)
                    if(node.matches('.hs-factor-node'))
                      factors.push(...[...node.querySelectorAll(':scope > .hs-factored-fraction [data-factor-id]')].flatMap(e=>Array(Number(e.dataset.factorPower || 1)).fill(e.dataset.factorId)));
                  const product={coefficient:leaf.querySelector('[data-coefficient]').dataset.coefficient,factors:factors.sort()};
                  if(JSON.stringify(product)!==JSON.stringify(expected[+leaf.dataset.ltdTerm]))throw Error(`altered residue ${r.id}`);
                  return +leaf.dataset.ltdTerm;
                });
                if(new Set(actual).size!==expected.length||actual.length!==expected.length)throw Error(`lost residue ${r.id} terms`);
              }
            }""")
            assert_math_labels(root)
            assert not errors, (source.name, errors)

        results = {}
        # Tadpoles and raised poles bend their edges: chevrons must follow the
        # curved split faces, not a straight frame through the middle.
        for name in ("triangle", "three-loop", "reordered", "tadpole", "raised"):
            page.set_content(
                (directory / f"ltd-{name}.html").read_text(encoding="utf-8")
            )
            page.locator("[data-residue-graph] > summary").click()
            page.locator(".lp-graph").wait_for(state="visible")
            results[name] = page.evaluate("""() => {
              const root=document.querySelector('.feynkit-ltd-result');
              const g=JSON.parse(root.querySelector('[data-ltd]').textContent);
              const svg=root.querySelector('.lp-graph');
              // Linnet's geometry bank owns every path: the explorer measures,
              // masks and shades nothing itself.
              let measured=0;
              for(const name of ['getPointAtLength','getTotalLength']) {
                const original=SVGGeometryElement.prototype[name];
                SVGGeometryElement.prototype[name]=function(...args){
                  if(this.closest('[data-ltd-drawing]'))measured++;
                  return original.apply(this,args);
                };
              }
              svg.linnetShade=()=>{throw Error('the LTD explorer must not shade with linnetShade');};
              const choose=id=>{const f=root.querySelector('[data-sum-input]');f.value=id;f.dispatchEvent(new KeyboardEvent('keydown',{key:'Enter',bubbles:true}));};
              const region=()=>{const r=root.querySelector('[data-region-layer]');return r?JSON.stringify([r.dataset.partitionKey,r.getAttribute('d')]):'none';};
              const poles=()=>JSON.stringify([...root.querySelectorAll('[data-pole-role=cut]')].map(e=>[e.dataset.poleEdge,e.dataset.poleSign]));
              const arrows=()=>JSON.stringify([...root.querySelectorAll('[data-momentum-edge]')].map(e=>[e.dataset.momentumEdge,...[...e.querySelectorAll('path')].map(p=>p.getAttribute('d'))]));
              const numbers=d=>(d.match(/-?(?:\\d+\\.?\\d*|\\.\\d+)(?:e[-+]?\\d+)?/gi)||[]).map(Number);
              // The split faces: the source half ends and the sink half starts there.
              const faces=physical=>{
                const half=flow=>numbers(svg.querySelector(`.lp-path[data-edge="${physical}"][data-flow=${flow}]`).getAttribute('d'));
                const s=half('source'),t=half('sink');
                return [[s[s.length-2],s[s.length-1]],[t[0],t[1]]];
              };
              // Linnet's drawing unit, in the points of the SVG coordinates.
              const UNIT=13.5;
              let pairs=0,cycles=0;
              for(const r of g.residues) {
                choose(r.id);
                if(svg.querySelector('mask')||root.querySelector('[data-linnet-shade-halfedge],[data-linnet-shade-node],[data-cutout-edge],[mask]'))
                  throw Error('the explorer masks or shades instead of drawing native geometry');
                const fixedPoles=poles(),fixedArrows=arrows();
                // Raised poles repeat surfaces as powers and sum several terms;
                // the exact products are checked per source above.
                const unique=values=>JSON.stringify([...new Set(values)].sort((a,b)=>a-b));
                const displayed=[...root.querySelectorAll('.lp-equation [data-surface]')].map(e=>+e.dataset.surface);
                if(unique(displayed)!==unique(r.terms.flatMap(t=>t.chains.flat())))throw Error('lost native denominator factors');
                for(const [key,pair] of Object.entries(r.propagator_factors)) {
                  const edge=+key;let fixedRegion;
                  for(let branch=0;branch<2;branch++) {
                    root.querySelector(`.lp-equation [data-factor-edge="${edge}"][data-surface="${pair[branch]}"]`).click();
                    if(fixedRegion&&fixedRegion!==region())throw Error('factor selection changed region');
                    fixedRegion=region();
                    // Independent oracle for Rust's spanning-tree partition.
                    const part=new Set([g.routing[edge].head]);let changed=true;
                    while(changed){changed=false;g.routing.forEach((e,i)=>{if(i!==edge&&!r.cuts.includes(i)&&part.has(e.tail)!==part.has(e.head)){part.add(e.tail);part.add(e.head);changed=true;}});}
                    if(part.has(g.routing[edge].tail))throw Error('selected edge did not separate forest');
                    const expected=JSON.stringify([...part].sort((a,b)=>a-b));
                    const key=r.edge_partitions[edge],shade=root.querySelector('[data-region-layer]');
                    if(JSON.stringify(g.partitions[key])!==expected)throw Error('wrong Rust partition');
                    if(!shade||shade.localName!=='path'||!shade.classList.contains('lp-region')||shade.dataset.partitionKey!==key)
                      throw Error('missing native vector partition outline');
                    if(JSON.stringify(shade.dataset.partitionNodes.split(',').map(Number))!==expected)throw Error('wrong partition vertices');
                    if(!shade.getAttribute('d').includes('C'))throw Error('partition outline is not a Kurvst path');
                    for(const p of svg.querySelectorAll('.lp-path')) {
                      const dense=g.edges.indexOf(+p.dataset.edge);
                      const variant=dense<0?'full':r.cuts.includes(dense)?'cut':dense===edge?'pole':'full';
                      if(p.dataset.variant!==variant)throw Error(`e${p.dataset.edge} drawn ${p.dataset.variant}, not ${variant}`);
                    }
                    const external=Array(g.routing[0].signature.external_signature.length).fill(0);
                    for(const e of Object.values(g.external_routing))e.external_coefficients.forEach((c,i)=>external[i]+=(+part.has(e.source)-+part.has(e.destination))*c);
                    const shifts=new Map(g.surfaces[pair[branch]].expression.external.map(([i,c])=>[i,+c]));
                    if(external.some((c,i)=>c!==(shifts.get(i)||0)))throw Error('external boundary differs from native surface');
                    const coeffs=new Map(g.surfaces[pair[branch]].expression.internal.map(([i,c])=>[g.edges[i],+c]));
                    for(const marker of root.querySelectorAll('[data-pole-edge]')) {
                      const physical=+marker.dataset.poleEdge,dense=g.edges.indexOf(physical),route=g.routing[dense];
                      const sigma=dense===edge?(branch===0?1:-1):(r.signs[dense]==='Reversed'?-1:1);
                      const incidence=+part.has(route.tail)-+part.has(route.head);
                      if(+marker.dataset.poleSign!==sigma)throw Error('wrong native pole sign');
                      if((coeffs.get(physical)||0)!==incidence*sigma)throw Error('region boundary disagrees with native surface');
                      if(marker.dataset.regionDirection!==(incidence?(sigma>0?'out':'in'):'none'))throw Error('pole marker has wrong region direction');
                      const cut=r.cuts.includes(dense),nominal=cut?g.gaps.cut:g.gaps.pole;
                      if(+marker.dataset.gapWidth!==nominal)throw Error('wrong nominal split gap');
                      // The Kurvst split opens a real gap at the edge midpoint;
                      // dashed edges only widen it past their dash pitch.
                      const [a,b]=faces(physical),opened=Math.hypot(b[0]-a[0],b[1]-a[1]);
                      if(opened<0.99*nominal*UNIT)throw Error(`e${physical}: no ${cut?'cut':'pole'} gap (${opened})`);
                      // One chevron or flat tick sits on each face of the gap,
                      // in the drawing's own coordinates: the marker is unrotated.
                      if(marker.hasAttribute('transform'))throw Error('pole marker is drawn in a rotated frame');
                      const v=numbers(marker.querySelector('.lp-cut-mark').getAttribute('d'));
                      const point=i=>[v[2*i],v[2*i+1]],mid=(p,q)=>[(p[0]+q[0])/2,(p[1]+q[1])/2];
                      // A chevron's back midpoint and tip straddle its face; a tick's ends do.
                      const marks=incidence?[[mid(point(0),point(2)),point(1)],[mid(point(3),point(5)),point(4)]]
                        :[[point(0),point(1)],[point(2),point(3)]];
                      marks.forEach(([back,front],i)=>{
                        const center=mid(back,front),face=[a,b][i];
                        if(Math.hypot(center[0]-face[0],center[1]-face[1])>0.5)
                          throw Error(`e${physical}: chevron ${i} is ${Math.hypot(center[0]-face[0],center[1]-face[1])} from its split face`);
                        if(incidence&&((front[0]-back[0])*(b[0]-a[0])+(front[1]-back[1])*(b[1]-a[1]))*incidence*sigma<=0)
                          throw Error('painted gap points the wrong way');
                      });
                    }
                    root.querySelector(`[data-surface-edge="${g.edges[edge]}"]`).dispatchEvent(new MouseEvent('click',{bubbles:true}));
                    if(+root.querySelector('.lp-equation [aria-pressed=true]').dataset.surface!==pair[1-branch])throw Error('tree edge did not switch pair');
                    if(fixedRegion!==region()||fixedPoles!==poles()||fixedArrows!==arrows())throw Error('inspection changed fixed routing');
                  }
                  pairs++;
                }
                for(const cut of r.cuts) {
                  const trigger=root.querySelector(`[data-trace-cut="${cut}"]`);
                  trigger.dispatchEvent(new PointerEvent('pointerover',{bubbles:true,pointerType:'mouse'}));
                  const cycle=root.querySelector(`[data-cycle-arrow="${g.edges[cut]}"]`);
                  if(!cycle||+cycle.dataset.cycleDirection!==(r.signs[cut]==='Reversed'?-1:1))throw Error('cycle does not explain native sign');
                  const mark=root.querySelector(`[data-cut-edge="${g.edges[cut]}"]`);
                  mark.dispatchEvent(new MouseEvent('click',{bubbles:true}));
                  const choices=g.residues.filter(x=>x.cuts.includes(cut)),at=choices.findIndex(x=>x.id===r.id);
                  if(+root.querySelector('[data-sum-input]').value!==choices[(at+1)%choices.length].id)throw Error('cut click did not navigate matching residues');
                  choose(r.id);cycles++;
                }
              }
              if(measured)throw Error(`the explorer measured ${measured} paths`);
              return {pairs,cycles};
            }""")
            assert not errors, errors

        source = (directory / "ltd-three-loop.html").read_text(encoding="utf-8")
        page.set_content(
            '<body data-theme="dark"><iframe style="width:736px;border:0" srcdoc="'
            + html.escape(source, quote=True)
            + '"></iframe></body>'
        )
        frame = page.frames[1]
        root = frame.locator(".feynkit-ltd-result")
        frame.wait_for_selector('.feynkit-ltd-result[data-theme="dark"]')
        initial = root.bounding_box()["height"]
        root.locator("[data-residue-graph] > summary").click()
        root.locator(".lp-path").first.wait_for()
        page.wait_for_function(
            "parseFloat(document.querySelector('iframe').style.height)>"
            + str(initial + 100)
        )
        field = root.locator("[data-sum-input]")
        field.fill("10")
        field.press("Escape")
        assert field.input_value() == "0"
        for invalid in ("", "-1", "1.5", "56"):
            field.fill(invalid)
            field.press("Enter")
            assert field.input_value() == "0"
            assert root.locator(".hs-status").inner_text()
        field.fill("10")
        root.get_by_role("button", name="Show tree residue 1", exact=True).click()
        assert field.input_value() == "1", "Unsubmitted input swallowed navigation"
        field.fill("10")
        field.press("Enter")
        assert root.locator("[data-sum-id]").evaluate_all(
            "nodes=>nodes.map(n=>+n.dataset.sumId)"
        ) == [0, 9, 10, 11, 55]
        assert root.locator("[data-sum-input]").bounding_box()["width"] < 32
        root.get_by_role("button", name="Show tree residue 55", exact=True).click()
        assert field.input_value() == "55"
        root.get_by_role("button", name="Show tree residue 0", exact=True).click()
        field.fill("1")
        field.press("Enter")
        assert root.locator("[data-residue-graph]").evaluate("e=>e.open")
        root.locator(".lp-equation [data-surface]").first.press("Enter")
        assert root.locator(".lp-equation [data-surface]").first.evaluate(
            "e=>document.activeElement===e"
        )
        camera = root.locator(".linnet-viewport")
        camera_handle = camera.element_handle()
        original = camera.get_attribute("viewBox")
        # The fitted canvas holds every partition outline, so it may start
        # below natural size; one step zooms by 5% from there.
        zoom_label = root.locator(".linnet-toolbar output")
        fitted = int(zoom_label.inner_text().rstrip("%"))
        assert 50 < fitted <= 100, fitted
        camera.press("+")
        zoomed = camera.get_attribute("viewBox")
        assert zoomed != original
        stepped = int(zoom_label.inner_text().rstrip("%"))
        assert abs(stepped - 1.05 * fitted) <= 1, (fitted, stepped)
        root.locator(".lp-equation [data-surface]").first.click()
        assert camera_handle.evaluate("e=>e.isConnected"), (
            "selection replaced Linnet's camera"
        )
        assert camera.get_attribute("viewBox") == zoomed
        marker = root.locator("[data-surface-edge]")
        before_surface = root.locator(".lp-equation [aria-pressed=true]").get_attribute(
            "data-surface"
        )
        marker.press("Enter")
        assert (
            root.locator(".lp-equation [aria-pressed=true]").get_attribute(
                "data-surface"
            )
            != before_surface
        )
        assert marker.evaluate("e=>e===document.activeElement")
        assert camera.get_attribute("viewBox") == zoomed
        # A drag that starts on a cut must pan, without selecting another tree.
        old_id = field.input_value()
        gap = root.locator("[data-cut-edge] rect").first
        point = gap.bounding_box()
        x, y = point["x"] + point["width"] / 2, point["y"] + point["height"] / 2
        page.mouse.move(x, y)
        page.mouse.down()
        page.mouse.move(x + 25, y + 15, steps=5)
        page.mouse.up()
        assert root.locator("[data-sum-input]").input_value() == old_id
        panned = camera.get_attribute("viewBox")
        assert panned != zoomed
        gap = root.locator("[data-cut-edge] rect").first
        old_id = field.input_value()
        gap.hover()
        target = gap.element_handle()
        page.wait_for_timeout(30)
        assert target.evaluate("e=>e.isConnected"), "hover replaced the click target"
        cut = gap.locator("..").get_attribute("data-pole-edge")
        sigma = gap.locator("..").get_attribute("data-pole-sign")
        key = f"pole-{cut}-{'minus' if sigma == '-1' else 'plus'}"
        assert root.locator(f'.lp-math-label[data-label-key="{key}"]').count() == 1
        assert_math_labels(root)
        gap.click()
        assert root.locator("[data-sum-input]").input_value() != old_id
        assert_math_labels(root)
        assert camera.get_attribute("viewBox") == panned
        assert camera_handle.evaluate("e=>e.isConnected")
        camera.press("0")
        assert camera.get_attribute("viewBox") == original
        root.locator("[data-residue-graph] > summary").click()
        root.locator(".lp-graph").wait_for(state="hidden")
        field.fill("10")
        field.press("Enter")
        root.locator(".lp-equation [data-surface]").first.click()
        assert not root.locator("[data-residue-graph]").evaluate("e=>e.open")
        root.locator("[data-residue-graph] > summary").click()
        root.locator(".lp-graph").wait_for(state="visible")
        assert camera_handle.evaluate("e=>e.isConnected")
        assert camera.get_attribute("viewBox") == original
        assert_math_labels(root)
        assert root.locator("[data-cut-edge]").evaluate_all(
            "nodes=>nodes.map(e=>+e.dataset.cutEdge).sort((a,b)=>a-b)"
        ) == root.evaluate("""root => {
            const g=JSON.parse(root.querySelector('[data-ltd]').textContent);
            return g.residues.find(r=>r.id===10).cuts.map(i=>g.edges[i]).sort((a,b)=>a-b);
        }""")
        page.mouse.move(0, 0)
        page.locator("body").evaluate("e=>e.dataset.theme='light'")
        frame.wait_for_selector('.feynkit-ltd-result[data-theme="light"]')
        root.screenshot(path=str(directory / "ltd-three-loop.png"))
        for width in (736, 360, 320):
            page.locator("iframe").evaluate("(e,w)=>e.style.width=w+'px'", width)
            page.wait_for_timeout(50)
            assert root.evaluate("e=>e.scrollWidth<=e.clientWidth+2"), width
        root.screenshot(path=str(directory / "ltd-mobile.png"))

        page.set_content((directory / "ltd-multiple.html").read_text(encoding="utf-8"))
        roots = page.locator(".feynkit-ltd-result")
        assert roots.count() == 2
        roots.first.locator('[data-sum-index="1"]').click()
        assert roots.nth(1).locator("[data-sum-input]").input_value() == "0"
        for root in roots.all():
            root.locator("[data-residue-graph] > summary").click()
            root.locator(".lp-graph").wait_for(state="visible")
            assert_math_labels(root)
        assert page.locator(".lp-graph [id]").evaluate_all(
            "nodes=>new Set(nodes.map(n=>n.id)).size===nodes.length"
        ), "Graph IDs leaked between display instances"

        # Exercise the real PyDiagramView CSP iframe (script-src 'none'), where
        # lazy <script> tags do not run synchronously on DOM insertion.
        csp_errors = []
        page.on(
            "console",
            lambda message: (
                csp_errors.append(message.text)
                if message.type == "error"
                and "content security policy" in message.text.lower()
                else None
            ),
        )
        csp_frame = mount_widget_csp(
            page, (directory / "ltd-triangle.html").read_text(encoding="utf-8")
        )
        csp_root = csp_frame.locator(".feynkit-ltd-result").first
        assert csp_root.get_attribute("data-ready") == "true"
        csp_root.locator("[data-residue-graph] > summary").click()
        csp_root.locator(".lp-graph .linnet-viewport [data-ltd-drawing]").wait_for(
            state="visible"
        )
        assert csp_root.locator(".lp-path").count() > 0
        assert (
            csp_root.locator(
                ".lp-region[data-region-layer][data-partition-key]"
            ).count()
            == 1
        )
        assert csp_root.locator(".lp-graph mask").count() == 0
        assert not csp_errors, csp_errors

        def check_widget_download(frame_root):
            # The sandbox blocks downloads in the frame: the host page saves it.
            with page.expect_download() as download:
                frame_root.locator('[data-export="download"]').click()
            assert download.value.suggested_filename.endswith("-residue-0.svg")
            exported = Path(download.value.path()).read_text(encoding="utf-8")
            assert exported.startswith("<svg") and "data-partition-key" in exported
            status = frame_root.locator(".hs-status")
            assert status.get_attribute("data-error") == "false", status.inner_text()
            assert "Downloaded" in status.inner_text()

        check_widget_download(csp_root)

        # The live Marimo widget's compact transport: anchors reference one
        # detail table and the interactive runtime arrives separately.
        compact_frame = mount_widget_csp(
            page,
            (directory / "widget-ltd-triangle.html").read_text(encoding="utf-8"),
            compact_runtime(),
        )
        compact_root = compact_frame.locator(".feynkit-ltd-result").first
        assert compact_root.get_attribute("data-ready") == "true"
        assert compact_root.evaluate(
            "root=>root.querySelector('[data-drawing]').content.querySelectorAll('[data-linnet-detail-ref]').length>0"
        )
        compact_root.locator("[data-residue-graph] > summary").click()
        compact_root.locator(".lp-graph .linnet-viewport [data-ltd-drawing]").wait_for(
            state="visible"
        )
        assert compact_root.locator(".lp-path").count() > 0
        assert compact_root.locator("[data-momentum-edge]").count() > 0
        assert compact_root.locator("[data-pole-edge]").count() > 0
        assert compact_root.evaluate(r"""root => [...root.querySelectorAll('.lp-math-label')]
            .every(label => /^translate\(/.test(label.getAttribute('transform')))""")
        assert_math_labels(compact_root)
        check_widget_download(compact_root)
        assert not csp_errors, csp_errors

        # The exported SVG is the displayed residue, standalone and inert.
        page.set_content((directory / "ltd-triangle.html").read_text(encoding="utf-8"))
        root = page.locator(".feynkit-ltd-result")
        root.locator("[data-residue-graph] > summary").click()
        root.locator(".lp-graph").wait_for(state="visible")
        with page.expect_download() as download:
            root.locator('[data-export="download"]').click()
        assert download.value.suggested_filename.endswith("-residue-0.svg")
        exported = Path(download.value.path()).read_text(encoding="utf-8")
        assert exported.startswith("<svg"), exported[:80]
        for needed in (
            'xmlns="http://www.w3.org/2000/svg"',
            "data-partition-key",
            'data-variant="cut"',
            "<math",
        ):
            assert needed in exported, needed
        for forbidden in ("data-ltd-hit", "<script", "<mask", "var(--"):
            assert forbidden not in exported, forbidden
        assert not errors, errors
        print(json.dumps(results))
        browser.close()


if __name__ == "__main__":
    main(Path(sys.argv[1]), *sys.argv[2:])
