import React from 'react';
import { describe, expect, test } from 'vitest';
import { render, screen } from '@testing-library/react';
import { HashRouter } from 'react-router-dom';
import Home from './home';

const links = [
  {
    route: '/catalog',
    title: 'Catalog',
    cardId: 'Catalog',
    name: 'catalog',
    cardTitle: 'Signature Catalog',
    description: 'All existing human and mouse signatures.',
    image: 'assets/images/Catalog-Icon.svg',
    showHomepage: true,
    about: '/about#catalog',
  },
  {
    route: '/association',
    title: 'Association',
    cardId: 'Association',
    name: 'association',
    cardTitle: 'Signature Association',
    description: 'Analyze signature association.',
    image: 'assets/images/Association-Icon.svg',
    showHomepage: true,
    about: '/about#association',
  },
  {
    route: '/faq',
    title: 'FAQ',
    showHomepage: false,
  },
];

function renderHome(props = { links }) {
  return render(
    <HashRouter>
      <Home {...props} />
    </HashRouter>
  );
}

// Desktop and mobile layouts render together (CSS hides one), so each card appears twice.
const LAYOUTS = 2;

describe('Home', () => {
  test('renders a card for each homepage link', () => {
    renderHome();
    expect(
      screen.getAllByRole('heading', { name: 'Signature Catalog' })
    ).toHaveLength(LAYOUTS);
    expect(
      screen.getAllByRole('heading', { name: 'Signature Association' })
    ).toHaveLength(LAYOUTS);
  });

  test('skips links hidden from the homepage', () => {
    renderHome();
    expect(screen.queryByText(/Go to FAQ/)).not.toBeInTheDocument();
  });

  test('card buttons link to their routes', () => {
    renderHome();
    expect(
      screen.getAllByRole('link', { name: /Go to Catalog/ })[0]
    ).toHaveAttribute('href', '#/catalog');
    expect(
      screen.getAllByRole('link', { name: /Go to Association/ })[0]
    ).toHaveAttribute('href', '#/association');
  });

  test('read more links point to the about anchors', () => {
    renderHome();
    const readMore = screen.getAllByRole('link', { name: /Read More/ });
    expect(readMore.map((a) => a.getAttribute('href'))).toEqual(
      expect.arrayContaining(['#/about#catalog', '#/about#association'])
    );
  });

  test('card images use the card title as alt text', () => {
    renderHome();
    expect(
      screen.getAllByRole('img', { name: 'Signature Catalog' })[0]
    ).toHaveAttribute('src', 'assets/images/Catalog-Icon.svg');
  });

  test('links to the about page from the banner', () => {
    renderHome();
    expect(
      screen.getAllByRole('link', { name: /Learn more about mSigportal/ })[0]
    ).toHaveAttribute('href', '#/about');
  });

  test('renders the title without cards when there are no links', () => {
    renderHome({ links: [] });
    expect(
      screen.getAllByRole('heading', { level: 1, name: 'mSigPortal' })
    ).not.toHaveLength(0);
    expect(
      screen.queryByRole('link', { name: /Go to/ })
    ).not.toBeInTheDocument();
  });
});
