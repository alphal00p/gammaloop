// The site bar and local contents drawer share one responsive state owner.
export function initializeNavigation() {
  const body = document.body;
  document.documentElement.classList.add('js');
  const narrow = matchMedia('(max-width: 52rem)');
  let focusedToggle;
  const globalToggle = document.querySelector('[data-portal-menu-toggle]');
  const globalNav = document.querySelector('#portal-navigation');
  const localToggle = document.querySelector('[data-menu-toggle]');
  const sidebar = document.querySelector('.docs-sidebar');
  let backdrop = document.querySelector('[data-sidebar-backdrop]');
  if (!backdrop && globalToggle) {
    backdrop = document.createElement('button');
    backdrop.type = 'button';
    backdrop.className = 'sidebar-backdrop';
    backdrop.dataset.sidebarBackdrop = '';
    backdrop.setAttribute('aria-label', 'Close navigation');
    body.append(backdrop);
  }
  if (backdrop) backdrop.tabIndex = -1;
  const setGlobal = (requested, restore = false) => {
    const open = requested && narrow.matches;
    if (open) setLocal(false);
    const focused = globalNav?.contains(document.activeElement);
    body.classList.toggle('portal-nav-open', open);
    globalNav?.classList.toggle('portal-nav-open', open);
    globalNav?.toggleAttribute('inert', narrow.matches && !open);
    globalToggle?.setAttribute('aria-expanded', String(open));
    globalToggle?.setAttribute('aria-label', open ? 'Close site navigation' : 'Open site navigation');
    const keepInert = body.classList.contains('sidebar-open');
    document.querySelectorAll('.docs-main, .docs-toc, .skip-link').forEach(element => element.toggleAttribute('inert', open || keepInert));
    document.querySelectorAll('.docs-local-bar, .portal-main, .portal-footer').forEach(element => element.toggleAttribute('inert', open));
    if (!open && restore && focused && narrow.matches) globalToggle?.focus();
  };
  const setLocal = (requested, focus = false) => {
    const open = requested && narrow.matches;
    if (open) setGlobal(false);
    body.classList.toggle('sidebar-open', open);
    sidebar?.toggleAttribute('inert', narrow.matches && !open);
    localToggle?.setAttribute('aria-expanded', String(open));
    localToggle?.setAttribute('aria-label', open ? 'Close documentation contents' : 'Open documentation contents');
    const background = document.querySelectorAll('.docs-main, .docs-toc, .skip-link');
    background.forEach(element => element.toggleAttribute('inert', open));
    // Reopen the drawer where the reader left it; recentre only when the
    // current page then falls outside the restored pane.
    if (open) restoreSidebarScroll();
    if (open && focus) {
      const target = sidebar?.querySelector('[aria-current="page"]') || sidebar?.querySelector('a, button, select');
      target?.focus({preventScroll: true});
      if (target) {
        const box = target.getBoundingClientRect();
        const pane = sidebar.getBoundingClientRect();
        if (box.top < pane.top || box.bottom > pane.bottom) sidebar.scrollTop += box.top - pane.top - pane.height / 2;
      }
    }
  };
  let storageKey = null;
  const readSavedState = () => {
    if (!storageKey) return {open: {}, scroll: null};
    try {
      const parsed = JSON.parse(sessionStorage.getItem(storageKey) || 'null');
      return {
        open: parsed && typeof parsed.open === 'object' && parsed.open ? parsed.open : {},
        scroll: typeof parsed?.scroll === 'number' && Number.isFinite(parsed.scroll) ? parsed.scroll : null,
      };
    } catch {
      return {open: {}, scroll: null};
    }
  };
  let savedState = {open: {}, scroll: null};
  // The closed mobile drawer is never scrolled, so its saved position is
  // applied once, on first desktop paint or first drawer open.
  let sidebarScrollRestored = true;
  const restoreSidebarScroll = () => {
    if (!sidebar || sidebarScrollRestored) return;
    sidebarScrollRestored = true;
    sidebar.scrollTop = savedState.scroll;
  };
  const persistSidebar = () => {
    if (!storageKey || !sidebar) return;
    // Until restored, the pane still reads 0: keep the saved position.
    const scroll = sidebarScrollRestored ? sidebar.scrollTop : savedState.scroll;
    try {
      sessionStorage.setItem(storageKey, JSON.stringify({open: savedState.open, scroll}));
    } catch {
      // Restricted storage should not affect navigation.
    }
  };
  const centerCurrentLink = () => {
    const current = sidebar?.querySelector('[aria-current="page"]');
    if (!current || narrow.matches) return;
    const box = current.getBoundingClientRect();
    const pane = sidebar.getBoundingClientRect();
    if (box.top < pane.top || box.bottom > pane.bottom) sidebar.scrollTop += box.top - pane.top - pane.height / 2;
  };
  // Enhance the existing groups only after JS loads: every link remains available without JS.
  const enhanceSidebar = () => {
    storageKey = sidebar ? `alphal00p-nav:${sidebar.getAttribute('aria-label') || 'docs'}` : null;
    savedState = readSavedState();
    sidebarScrollRestored = savedState.scroll === null;
    sidebar?.querySelectorAll('.sidebar-group').forEach((group, index) => {
      const title = group.querySelector(':scope > .sidebar-group-title');
      if (!title || group.querySelector(':scope > .sidebar-group-panel')) return;
      const groupKey = title.textContent.trim();
      const panel = document.createElement('div');
      panel.className = 'sidebar-group-panel';
      panel.id = `contents-group-${index}`;
      const items = document.createElement('div');
      items.className = 'sidebar-group-items';
      while (title.nextSibling) items.append(title.nextSibling);
      panel.append(items);
      const button = document.createElement('button');
      button.type = 'button';
      button.append(...title.childNodes);
      button.setAttribute('aria-controls', panel.id);
      const hasCurrent = !!group.querySelector('[aria-current]') || !!items.querySelector('[aria-current]');
      const savedOpen = groupKey ? savedState.open[groupKey] : undefined;
      const expanded = hasCurrent || (typeof savedOpen === 'boolean' ? savedOpen : index === 0);
      const applyExpanded = (next) => {
        button.setAttribute('aria-expanded', String(next));
        panel.dataset.expanded = String(next);
        panel.toggleAttribute('inert', !next);
      };
      applyExpanded(expanded);
      button.addEventListener('click', () => {
        const next = button.getAttribute('aria-expanded') !== 'true';
        applyExpanded(next);
        if (groupKey) savedState.open[groupKey] = next;
        persistSidebar();
      });
      title.append(button);
      group.append(panel);
    });
  };
  const syncCurrent = (pathname) => {
    if (!sidebar) return;
    const normalized = pathname.replace(/index\.html$/, '');
    let active = null;
    sidebar.querySelectorAll('a.sidebar-link[href]').forEach((link) => {
      let match = false;
      try {
        match = new URL(link.href, location.href).pathname.replace(/index\.html$/, '') === normalized;
      } catch {}
      if (match) {
        link.setAttribute('aria-current', 'page');
        active = link;
      } else if (link.getAttribute('aria-current') === 'page') {
        link.removeAttribute('aria-current');
      }
    });
    if (active) {
      const panel = active.closest('.sidebar-group-panel');
      const group = active.closest('.sidebar-group');
      const button = group?.querySelector(':scope > .sidebar-group-title > button');
      if (panel && button && button.getAttribute('aria-expanded') !== 'true') {
        button.setAttribute('aria-expanded', 'true');
        panel.dataset.expanded = 'true';
        panel.removeAttribute('inert');
        const groupKey = button.textContent.trim();
        if (groupKey) savedState.open[groupKey] = true;
        persistSidebar();
      }
      requestAnimationFrame(centerCurrentLink);
    }
  };
  const refreshSidebar = () => {
    enhanceSidebar();
    requestAnimationFrame(() => {
      if (!narrow.matches) restoreSidebarScroll();
      centerCurrentLink();
    });
  };
  enhanceSidebar();
  if (sidebar) {
    let scrollTimer = 0;
    sidebar.addEventListener('scroll', () => {
      clearTimeout(scrollTimer);
      scrollTimer = setTimeout(persistSidebar, 120);
    }, {passive: true});
    addEventListener('pagehide', persistSidebar);
  }
  requestAnimationFrame(() => {
    if (!narrow.matches) restoreSidebarScroll();
    const current = sidebar?.querySelector('[aria-current="page"]');
    if (!current || narrow.matches) return;
    const box = current.getBoundingClientRect();
    const pane = sidebar.getBoundingClientRect();
    if (box.top < pane.top || box.bottom > pane.bottom) sidebar.scrollTop += box.top - pane.top - pane.height / 2;
  });
  const close = () => {
    const localFocused = sidebar?.contains(document.activeElement);
    setLocal(false);
    setGlobal(false, true);
    if (localFocused && narrow.matches) localToggle?.focus();
  };
  close();
  requestAnimationFrame(() => body.classList.add('nav-ready'));
  narrow.addEventListener('change', () => {
    const globalFocused = document.activeElement === globalToggle || focusedToggle === globalToggle;
    const localFocused = document.activeElement === localToggle || focusedToggle === localToggle;
    close();
    if (!narrow.matches && sidebar) {
      restoreSidebarScroll();
      const current = sidebar.querySelector('[aria-current="page"]');
      if (current) {
        const box = current.getBoundingClientRect();
        const pane = sidebar.getBoundingClientRect();
        if (box.top < pane.top || box.bottom > pane.bottom) sidebar.scrollTop += box.top - pane.top - pane.height / 2;
      }
    }
    if (!narrow.matches && globalFocused) (globalNav?.querySelector('[aria-current]') || globalNav?.querySelector('a'))?.focus();
    if (!narrow.matches && localFocused) (sidebar?.querySelector('[aria-current="page"]') || sidebar?.querySelector('a, button, select'))?.focus();
  });
  globalToggle?.addEventListener('click', () => {
    const open = globalToggle.getAttribute('aria-expanded') !== 'true';
    setGlobal(open);
    if (open) (globalNav?.querySelector('[aria-current]') || globalNav?.querySelector('a'))?.focus();
  });
  localToggle?.addEventListener('click', () => setLocal(!body.classList.contains('sidebar-open'), true));
  backdrop?.addEventListener('click', () => {
    if (body.classList.contains('portal-nav-open')) { setGlobal(false); globalToggle?.focus(); return; }
    setLocal(false); localToggle?.focus();
  });
  sidebar?.addEventListener('click', event => { if (event.target.closest('a')) { persistSidebar(); setLocal(false); } });
  globalNav?.addEventListener('click', event => { if (event.target.closest('a')) setGlobal(false); });
  document.addEventListener('click', event => {
    if (!event.target.closest('.portal-header')) setGlobal(false, true);
  });
  document.addEventListener('focusin', event => {
    focusedToggle = event.target === globalToggle || event.target === localToggle ? event.target : null;
    if (!event.target.closest('.portal-header')) setGlobal(false);
    if (body.classList.contains('sidebar-open') && !event.target.closest('.docs-sidebar, .docs-local-bar, [data-sidebar-backdrop]')) setLocal(false);
  });
  document.addEventListener('keydown', event => {
    if (event.key !== 'Escape') return;
    if (body.classList.contains('sidebar-open')) { setLocal(false); localToggle?.focus(); event.preventDefault(); }
    else if (globalToggle?.getAttribute('aria-expanded') === 'true') { setGlobal(false); globalToggle.focus(); event.preventDefault(); }
  });
  return {close, syncCurrent, refreshSidebar};
}
