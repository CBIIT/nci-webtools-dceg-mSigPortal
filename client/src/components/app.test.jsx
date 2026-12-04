import React from 'react';
import { afterEach, beforeEach, describe, expect, test, vi } from 'vitest';
import { render, screen } from '@testing-library/react';
import { Provider } from 'react-redux';
import { store } from '@/services/store';
import App from './app';

// Plotly needs canvas/blob APIs that jsdom lacks; no plots render on the homepage.
vi.mock('react-plotly.js', () => ({ default: () => <div /> }));
vi.mock('react-plotly.js/factory', () => ({ default: () => () => <div /> }));

function renderApp() {
  return render(
    <Provider store={store}>
      <App />
    </Provider>
  );
}

describe('Homepage start-up', () => {
  beforeEach(() => {
    window.location.hash = '#/';
  });

  afterEach(() => {
    vi.restoreAllMocks();
  });

  test('shows the portal title', () => {
    renderApp();
    const headings = screen.getAllByRole('heading', {
      level: 1,
      name: 'mSigPortal',
    });
    expect(headings.length).toBeGreaterThan(0);
    expect(
      screen.getAllByText(/Integrative Mutational Signature Portal/).length
    ).toBeGreaterThan(0);
  });

  test('shows the header banner and site search', () => {
    renderApp();
    expect(
      screen.getByText('An official website of the United States government')
    ).toBeInTheDocument();
    expect(screen.getByRole('search')).toBeInTheDocument();
    expect(screen.getByRole('searchbox', { name: 'search' })).toBeEmpty();
  });

  test('shows a card for each homepage tool', () => {
    renderApp();
    for (const title of [
      'Signature Catalog',
      'Signature Visualization',
      'Signature Extraction',
      'Signature Exploration',
      'Signature Association',
      'API Access',
    ]) {
      expect(
        screen.getAllByRole('heading', { name: title }).length
      ).toBeGreaterThan(0);
    }
    expect(
      screen.queryByRole('heading', { name: 'Signature Refitting' })
    ).not.toBeInTheDocument();
  });

  test('navbar links to the main pages', () => {
    renderApp();
    for (const [title, href] of [
      ['Home', '#/'],
      ['Catalog', '#/catalog'],
      ['Visualization', '#/visualization'],
      ['About', '#/about'],
    ]) {
      expect(screen.getAllByRole('link', { name: title })[0]).toHaveAttribute(
        'href',
        href
      );
    }
  });

  test('shows the footer with a version line', () => {
    renderApp();
    expect(
      screen.getAllByText(/Division of Cancer Epidemiology and Genetics/).length
    ).toBeGreaterThan(0);
    expect(screen.getByText(/Version:/)).toBeInTheDocument();
  });

  test('opens no modal at start-up', () => {
    renderApp();
    expect(screen.queryByRole('dialog')).not.toBeInTheDocument();
  });

  test('makes no network requests at start-up', () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch');
    renderApp();
    expect(fetchSpy).not.toHaveBeenCalled();
  });
});
