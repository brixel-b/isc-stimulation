import asyncio
from playwright.async_api import async_playwright
async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch(args=['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'])
        for f in ('a', 'b', 'c'):
            pg = await b.new_page(viewport={'width': 1200, 'height': 1000}, device_scale_factor=2); await pg.goto(f'file:///home/claude/gts_up/pub3d_{f}.html'); await pg.wait_for_timeout(10000)
            await pg.screenshot(path=f'pub3d_{f}.png'); await pg.close()
        await b.close()
asyncio.run(main())
